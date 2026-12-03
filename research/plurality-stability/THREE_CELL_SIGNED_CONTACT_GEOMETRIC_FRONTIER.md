# The geometric frontier at three quarters

The geometric replay excludes exactly \(1040558279/1073741824\)
of the original ambient moment box at \(r=3/4\), about 96.91%.
It refines the earlier 31.41% cover while retaining a nonempty
frontier. The measure here is the volume of the rectangular
parameter domain. It assigns no distribution to actual maximizers.
[Adaptive parent](three_cell_signed_contact_adaptive_verification.json) ·
[Geometric receipt](three_cell_signed_contact_geometric_verification.json)

## Directed centroid and covariance conditions

Write the centroid rows as \(u_i B\) in the simplex gauge, with
\(B=\left(\begin{smallmatrix}a&b\\ b&d\end{smallmatrix}\right)\succeq 0\).
The contact lower bound on
\(W_1(A)=(3/2)(a^2+2b^2+d^2)\) can be combined with \(b^2\le ad\)
within each box. The maximum first-moment value and the usual
one-label centroid bound give independent exclusions. For the last
bound, the larger squared norm among labels 1 and 2, using label
0 as the horizontal simplex direction, is
\[
 \frac14\left(a^2+4b^2+3d^2+2\sqrt3\,|b|(a+d)\right).
\]
Its lower bound uses the same \(b\) throughout.
[Right-contact first-moment bound, SC5](THREE_CELL_SIGNED_CONTACT_TEST.md#a-right-contact-purity-cut-through-three-quarters) ·
[Sharp first-moment maximum](QUANTITATIVE_SIMPLEX_FIRST_MOMENT_STABILITY.md)

For a symmetric direction \(V\), put \(v_i=u_i V\).
The centroid support in direction \(V\) obeys
\[
 \frac32\operatorname{tr}(BV)\le H(h),\qquad
 H(h)=\mathbb E\max_i v_i\cdot(X+h),\quad X\sim\gamma_2 .
\]
Indeed the balanced masses cancel \(\sum_i v_i\cdot h/3=0\).
At \(h=0\), Gaussian symmetry gives
\(H(0)=(\phi(0)/2)\sum_{i<j}|v_i-v_j|\). For three real
numbers the sum of their three absolute pairwise differences is
twice their range. Apply this to the three Gaussian scores
and use the Gaussian absolute first moment.

If the three vectors form a nondegenerate triangle, set
\(g=\sum_i (\pi-\theta_i)v_i/(2\pi)\), where \(\theta_i\) is
its interior angle at \(v_i\). Then \(g=\nabla H(0)\).
The weights are the Gaussian probabilities of the normal cones.
For a unit vector \(e\), the slope of the maximum in direction
\(e\) lies between the smallest and largest \(e\cdot v_i\).
Differentiating its Gaussian average shows that
\[
 \partial_{ee}H(h)\le \phi(0)(\max_i e\cdot v_i-\min_i e\cdot v_i)
                      \le L=\phi(0)\operatorname{diam}\{v_i\}.
\]
In this derivative, multiply the directional slope by \(e\cdot X\).
Its positive and negative Gaussian first moments have the same
magnitude \(\phi(0)\), giving the range bound. Taylor's inequality at
\(h=-g/L\) therefore gives \(H(h)\le H(0)-|g|^2/(2L)\).
For rank-one directions, bottom, middle and top Gaussian thirds
assigned in increasing slope order give the balanced support by
one-dimensional rearrangement. The bank contains all 290 primitive
integer symmetric directions with entries in \([-3,3]\). Arb
encloses their supports and rounds them upwards to dyadic numbers.
The box tests compare directed integer endpoints against these bounds.

For a label of probability \(p\) and a unit vector \(e\), put
\(Z=e\cdot X\). For any \(c\in\mathbb R\) and \(q>0\),
\[
 \int (Z-c)^2 1_A\,d\gamma
 \ge pq^2-\mathbb E[(q^2-(Z-c)^2)_+]
 \ge pq^2-\mathbb E[(q^2-Z^2)_+].
\]
The second inequality follows by layer cake, since each interval
of fixed radius has maximal Gaussian mass when centered.
Take \(c=\mathbb E[Z\mid A]\). With \(q=3/7\) for \(p=1/3\)
and \(q=1\) for \(p=2/3\), this gives positive scalar lower
bounds on the unnormalized covariance matrices of a label and
its complement. The checker subtracts the corresponding scalar
multiple of the identity and tests the diagonal and determinant
conditions for the residual positive semidefinite matrix.

For the normalized Hermite \(H=(Z^2-1)/\sqrt2\), the upper
bound \(\int H1_A\le\mathbb E H_+=\sqrt2\phi(1)\) follows by
discarding the negative part. The lower bound at probability
\(1/3\) follows from the mass-price inequality
\(\int H1_A\ge c/3-\mathbb E[(c-H)_+]\), with
\(c=((3/7)^2-1)/\sqrt2\). The \(xy\) coefficient is bounded in
absolute value by \(\mathbb E[(XY)_+]=1/\pi\) for independent
standard Gaussian coordinates. The three label coefficients
sum to zero at each nonconstant Hermite.
[Directed checks](three_cell_signed_contact_geometry.py)

## Factored subdivision and replay

Of the 799 boxes in the adaptive frontier, the direct geometry pass
excludes 302. The remaining boxes share 36 distinct projections onto
\((a,b,d)\). For each projection, the checker builds a binary tree
of depth at most 11 with splits in the centroid coordinates only.
A projected exclusion applies to every compatible quadratic box.
The 3,192 projected prunes and 6,624 projected survivors are stored
once per projected tree. On their surviving products with the
original quadratic boxes, the checker reapplies the covariance and
coordinate constraints. This yields 24,852 additional conditional
prunes, stored as checked bit masks over each projected frontier.
The remaining full boxes number 68,456. They are much smaller than
the 799 parents.

The verifier replays the original root receipt, checks complete
binary subdivision of each projected root, checks all covariance
masks, and recomputes the exact volume. A projected subbox of local
depth \(j\) in an original leaf of depth \(k\) has ambient fraction
\(2^{-j-k}\). Distinct original leaves are disjoint up to boundaries
even when they share the same projection. Regeneration produces the
same compact receipt.

    .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_centroid.py \
      --verify research/plurality-stability/three_cell_signed_contact_geometric_verification.json

The same command with `--materialize /tmp/centroid-frontier.json`
writes a full receipt that the signed-contact solver can resume.
The compact receipt is the retained proof input.
[Factored verifier](check_three_cell_signed_contact_centroid.py)

## Priced support at the regret scale

The priced evaluator now combines the coefficients of the shared
Hermite polynomials before enclosing their values. It also exploits
\(K=L-S/3\), where \(K,L,S\) denote signed loss, ordinary loss
and scaled slope. The cost difference between two competing
labels cancels the reference score terms exactly. For a fixed
baseline label in a polar panel, switched costs are bounded
using both the ranges and the means of its two competitor
differences. The function \(\min(0,s,t)\) is concave, and the
sum of its values at the low-low and high-high corners is
at least the sum at the other two corners. The affine
interpolants on the two triangles sharing the off-diagonal
are therefore both global lower bounds on the rectangle.
Their Gaussian means give the directed switch bound. The evaluator
also retains the independent pointwise lower bound.

There is a separate bound when the weighted loss to a competitor
is bounded below by \(\eta\min(t,1)\) with \(\eta>0\), where
\(t\) is the inward normal distance to the pair line.
The signed score of the simplex gives a floor
\(\min(t,1)/41\). The linked-loss representations use
\(0\le S\le(20/7)L\) and \(S\le60K\).
Let \(H\ge0\) bound the remaining competitor advantage on a
panel of Gaussian mass \(w\), with \(t\ge t_0\) and tangent
projection in an interval \(J\). Its switch charge is bounded by
\[
 w(H-\eta)_+
 +\phi(0)\gamma_1(J)\frac{(\min(H,\eta)-\eta t_0)_+^2}{2\eta}.
\]
This uses the identity
\((H-\eta\min(t,1))_+=(H-\eta)_++(\min(H,\eta)-\eta t)_+\).
Integrate the second term on \([t_0,\infty)\) with the normal
density bounded by \(\phi(0)\). For \(H<\eta\) the resulting
bound is quadratic in \(H\). Thus a perturbation with
\(H=O(\sqrt{R_1})\) admits an \(O(R_1)\) core charge without
resolving the transverse width by uniform subdivision.

On an \(8\times8\) grid with cutoff 8, take the label field
\(2K+\delta(H_{0,x}-H_{1,x})\) and zero prices. Subtract the
simplex field value and divide by \(\delta^2\). The directed
lower bounds stay near \(-66.53\) for \(\delta=10^{-3},10^{-4},
10^{-5}\), and near \(-35.98\) for the last two values with 24
selective panel bisections. The bounds still fall short of
positivity. The tail charge remains separate. These checks
illustrate regret-scale evaluation and contribute no exclusions
to the geometric receipt.

A resumed search can place the next priced witnesses on a different
Gaussian grid. Each leaf records its proof grid and any selective
panel refinement. Replay keeps the original coordinate enclosures
and evaluates each leaf on its own proof grid. The geometric cover
and these integration bounds concern the fixed correlation \(3/4\).
[Wider-strip score floor](THREE_CELL_SIGNED_CONTACT_NORMALIZED_LOCAL.md#a-sharper-local-cutoff) ·
[Directed assignment evaluator](three_cell_signed_contact_assignment.py) ·
[Resumable driver](check_three_cell_signed_contact_global.py)

## Centroid-conditioned projected second moments

Let \(f_i(z)=\mathbb P(X\in A_i\mid e\cdot X=z)\) for a unit vector
\(e\), where \(X\sim\gamma_2\). For any one label, write its projected
mass, first moment and raw second moment as \(p,m,v\). Here
\(0\le f_i\le1\) and \(\sum_i f_i=1\). If \([a,b]\) has the prescribed
mass and first moment, its raw second moment
\[
 V_p(m)=p+a\phi(a)-b\phi(b)
\]
is the minimum. The integral of
\((z-a)(z-b)(f_i-1_{[a,b]})\) is nonnegative pointwise.
Its mass and first-moment terms integrate to zero, leaving the
difference in second moments. To see existence, set
\(a=\Phi^{-1}(u)\), \(b=\Phi^{-1}(u+p)\) for \(0<u<1-p\).
The interval centroid \(\phi(a)-\phi(b)\) has derivative \(b-a>0\)
and reaches the two tail centroids in the limits. Those are the
extreme first moments by the corresponding linear threshold
inequality. Applying the same argument to the complement gives the
sharp upper bound \(1-V_{1-p}(-m)\).

For replay it is enough to use supporting affine functions
of \(|m|\). For any \(a,b\) with \(a\le b\) and \(a+b\ge0\), the
inequality and its reflection give
\[
 v\ge (a+b)|m|-abp
       +(1+ab)(\Phi(b)-\Phi(a))-b\phi(a)+a\phi(b).
\]
The right side comes from integrating the negative part of the
quadratic on \([a,b]\). This enclosure is valid for any chosen width
even if the numerical mass search stops before reaching \(p\).
The checker uses dyadic slopes and widths and rounds the intercepts
down. It evaluates the upper hull at a rounded-down lower bound on
\(|m|\). The complement construction then yields an upper bound
on \(v\). The tables for masses \(1/3,2/3\) are reused for every
label in fourteen directions.

The exact sum of the three raw second moments in every direction
is 1. This gives another rejection after intersecting the scalar
bounds with the projected quadratic box. A further pass works on
the centered second-moment matrices
\[
 H_i=\begin{pmatrix}\sqrt2\,q_{i,xx}&q_{i,xy}\\
                        q_{i,xy}&\sqrt2\,q_{i,yy}\end{pmatrix}.
\]
It scales their entries by \(3\cdot 2^{42}\) and encloses them
outwards by integers. A projection along \((a,b)/\sqrt{a^2+b^2}\)
then has integer coefficients \(a^2,2ab,b^2\). Bounds on one coordinate
follow by subtracting the extrema of the other terms and rounding
the inferred interval outwards. Two sweeps propagate these
inequalities and \(\sum_i H_i=0\) in the same box. A contradiction
excludes the entire box.
[Directed bounds](three_cell_signed_contact_projection.py)

## Joint quadratic support and symmetry

For rational scores \(P_i(z)=\lambda_i z^2+\mu_i z+\beta_i\), the
pointwise winner inequality gives
\[
 \sum_i(\lambda_i v_i+\mu_i m_i+\beta_i/3)
 \le \mathbb E\max_i P_i(Z),\qquad Z\sim\gamma_1.
\]
The weighted sum is affine in the nine box coordinates. The
verifier encloses pairwise crossings of the quadratics with Arb,
merges overlapping brackets, and picks the exact winner at a
rational point of each intervening interval. The winner stays
constant there. Integration uses the three Gaussian interval
moments with primitives \(\Phi(z),-\phi(z),\Phi(z)-z\phi(z)\).
Within each root bracket, take the largest lower score bound and
the largest upper score bound. The resulting range encloses the
winning value and is multiplied by the bracket mass. Equal polynomials and zero-width brackets give
the same integral regardless of the choice of tied label.

Numerical balance prices propose coefficients only. Each exclusion
must compare a directed lower bound on the affine left side with a
directed upper bound on the envelope. The tested order-two bank uses
eight directions and primitive slopes in \([-2,2]^4\) with the third
polynomial zero. After sharp projected propagation it supplies no
additional single-cut exclusions on the retained cover.
[Gaussian quadratic envelope](three_cell_signed_contact_envelope.py)

A simultaneous orthogonal symmetry \(Q\) of the simplex and label
permutation with \(Qu_i=u_{\pi(i)}\) transforms \(B\) to \(QBQ^{\mathsf T}\)
and \(H_i\) to \(QH_iQ^{\mathsf T}\) in label \(\pi(i)\). The trace
and the right-contact hypotheses are invariant. The traceless
centroid coordinates \(((a-d)/2,b)\) are rotated by twice the
rotation angle of \(Q\), or reflected. Every orbit therefore has a
representative in
\[
 a\ge d,\qquad b\ge0,\qquad 2b\le\sqrt3(a-d).
\]
For a rectangular centroid box, put \(x=a_{\max}-d_{\min}\).
The intersection with this wedge is empty exactly if \(x<0\),
\(b_{\max}<0\), or \(b_{\min}>0\) and \(4b_{\min}^2>3x^2\).
The last comparison is applied after the first two. The closed
boundary is retained. The wedge is optional when materializing
a resume receipt. Wedge discards account for equivalent
representatives and are tracked separately from infeasibility.

## Projected replay and remaining obstruction

The projected cuts remove 16,749 of the 68,456 surviving boxes,
followed by 2,505 more from propagation. The additional excluded
fraction of the original ambient box is \(7225271/1073741824\).
The total excluded fraction is \(523891775/536870912\), about 97.58%,
with 49,202 boxes left. The optional wedge leaves 5,643 representatives,
with ambient volume \(8395/2097152\) of the original root.

    .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_projection.py \
      --verify research/plurality-stability/three_cell_signed_contact_projection_verification.json

Use `--materialize /tmp/contact-resume.json --d3` on that command to
write a resume input restricted to the wedge. The replayer checks
the entire earlier cover and the new proof masks. The compact
receipt stores the exact inherited hash, mask indices and
any rational quadratic support witnesses.
[Verifier](check_three_cell_signed_contact_projection.py) ·
[Projected receipt](three_cell_signed_contact_projection_verification.json)

Pure moment feasibility cannot remove every remaining box. Let
\(T_i\) denote the three regular sectors, and use \(T_i\) outside
the disk of radius \(R=3/4\) and \(ST_i\) inside, where
\[
 S=\frac1{41}\begin{pmatrix}40&9\\9&-40\end{pmatrix}.
\]
This is an ordinary partition balanced at each radius. Set
\[
 \alpha=\operatorname{erf}(R/\sqrt2)-\sqrt{2/\pi} R e^{-R^2/2},
 \qquad
 \beta=1-(1+R^2/2)e^{-R^2/2}.
\]
Integrating the first and second radial moment densities over the
disk gives the fractions \(\alpha\) and \(\beta\), respectively.
The centroid matrix is \(\sqrt{3/(8\pi)}((1-\alpha)I+\alpha S)\).
The centered second-moment matrices are
\((1-\beta)H_i(T)+\beta S H_i(T)S\). Centering by the overall
Gaussian identity gives this formula because every radius has equal
label masses, and the degree-two trace of each label is zero.
The receipt checks strict membership in the wedge and in the
interior of a surviving box, with aligned first-moment regret
about \(0.0340\), above the local cutoff.

In fact the box contains an open set of realizable moment vectors.
Mix this assignment with a small constant uniform assignment.
The moments remain strictly in the box, and the label weights
are uniformly interior. On a bounded open square, the Gram matrix
of the Hermites of degree at most two is positive definite, since
a nonzero quadratic polynomial cannot vanish on that square.
Perturb the first two label weights by independent linear
combinations of these Hermites supported on the square, with
opposite total change to the third. The Gram matrix realizes all
sufficiently small prescribed moment changes preserving masses
and the linear alignment constraints. Strict positive definiteness
of \(B\) persists. Finite purification realizes each tuple by an
ordinary partition. Hence even exact feasibility cuts on the
first two degrees leave part of the frontier. The displayed
partition itself is strictly suboptimal by equal-width radial
untwisting. The needed exclusion must distinguish such feasible
moment profiles using contact, stationarity or stability.
[Finite purification](THREE_CELL_HERMITE_SEPARATION.md) ·
[Radial untwisting](THREE_CELL_RADIAL_UNTWISTING.md)


The resumed priced tests on the wedge visited 24 boxes with the
constraint-generation proposer on a \(16\times12\) grid, and 12
boxes with the direct proposer on a \(24\times16\) grid. The cutoff
was 8, with selective depth 2 and panel budget 24 in both runs.
Neither yielded an additional exclusion. The direct proposer now
honors the documented zero cut-limit setting. The search remains
incomplete at \(3/4\), and the certified global interval is unchanged.

    .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_global.py \
      --resume /tmp/contact-resume.json --budget 12 --dual 12 \
      --proof-grid 24 16 8 --support-refinement 2 24 --cut-limit 0 \
      --reuse 8 --no-sweep --axis-probes 0 --workers 3 --geometry

Change the trial budgets to 24, proof grid to 16 12 8, and cut
limit to 48 to repeat the constraint-generation probe. The generation
and replay used Python 3.12.3, python-flint 0.9.0, NumPy 1.26.4,
and SciPy 1.14.1. The proof of each retained exclusion uses
directed arithmetic and does not depend on floating optimization.

## A shared residual budget for stationary winners

Let \(f=1_A\), \(t=1_T\) and \(P=\Pi_{\le2}\). For either
\(u=f\) or \(u=f-t\), put \(F=(I-P)u\), \(R=T_r F\), and
\[
 H=T_r f-R-\beta .
\]
Thus \(H=T_r P f-\beta\) in the absolute formulation, and
\(H=T_r t+T_rP(f-t)-\beta\) in the transfer formulation. The
prices \(\beta\) are the centered stationary prices. Write \(K_i\)
for the cone of score vectors whose \(i\)-th coordinate is largest.
For the actual label \(i\) at \(x\), stationarity gives
\(H(x)+R(x)\in K_i\). Consequently for every real \(\lambda\),
\[
 \int\operatorname{dist}^2\bigl(H(x)+\lambda F(x),K_{A(x)}\bigr)\,d\gamma(x)
 \le \|R-\lambda F\|_2^2
 =E-2\lambda B+\lambda^2 M,                                  \tag{RW}
\]
where \(M=\|F\|_2^2\), \(B=\langle F,R\rangle\), and
\(E=\|R\|_2^2\). On a proposed label \(i\), the value of \(F\) is
\(\mathbf e_i-Pf\) or \(\mathbf e_i-t-P(f-t)\). The left side is
therefore linear in the assignment at a fixed head and prices.
If the two competitor gaps are \(a\ge b\), its pointwise cost is
\[
 \begin{cases}
 0,&a\le0,\\
 a^2/2,&a>0,\ b\le a/2,\\
 2(a^2+b^2-ab)/3,&a>0,\ b>a/2.
 \end{cases}
\]
Indeed the smallest correction in the single-active case splits the
gap equally between the candidate and the larger competitor. In
the two-active case the corrected scores are all their original
mean. The cone distance is nondecreasing in each gap because
increasing either gap shrinks the feasible correction set.

All shifts share \(M,B,E\). In particular \(\lambda=r^3/2\) gives
\(\|R-\lambda F\|_2^2\le r^6 M/4\) by the tail spectrum, and
\(E\) itself is the residual energy at \(r^2\). At \(r=3/4\),
\(r^2=9/16\) is in the proved simplex interval. The absolute and
transfer bounds are respectively
\[
 E_f\le S_{r^2}(T)-1/3-r^2W_1(f)-r^4W_2(f),\qquad
 E_{f-t}\le 2L_{r^2}-r^2W_1(f-t)-r^4W_2(f-t).
\]
The transfer inequality follows from
\(S_a(f-t)=S_a(A)-S_a(T)+2L_a\) at \(a=r^2\).
The same identity, its correlation derivative, and the known
degree-one and degree-two reference coefficients link the
absolute and transfer energies in the linear program. The
tails after the explicit spectral degrees each retain their
total mass, energy at \(r\), energy at \(r^2\), and scaled slope.
Their coefficients obey the corresponding scalar kernel bounds
for every omitted degree.

There are separate rank-one constraints for the same winner
condition. For labels \(i,j\), charge the squared positive
unpriced gap on \(A_i\) and the squared positive reverse gap on
\(A_j\), after the shift and with the estimated prices.
This is at most \(\|(R_i-R_j)-\lambda(F_i-F_j)\|_2^2\).
The spectral cap is
\[
 \max\{\lambda^2,(r^3-\lambda)^2\}\|F_i-F_j\|_2^2 .
\]
For \(u=f\), the unprojected contrast has squared norm \(2/3\).
For \(u=f-t\), that norm is the integral of the squared difference
between the assigned and reference label contrasts, an exact
linear assignment feature. Subtract the retained contrast norm
using its quadratic tangents. The price-free versions of these
bounds move the price vector or contrast to the residual.
Orthogonality to constants adds only its squared norm to the
energy budget. The main test includes both formulations, the
two contrast shifts \(0,r^3/2\), and the previous transport
identities with a shared tail Schur bound. None of these rows
requires connected cells or a differentiable interface.

[Stationary winner prices](THREE_CELL_SIGNED_CONTACT_GLOBAL_SOLVER.md#the-moment-domain) ·
[Transport identities](GAUSSIAN_MEASURE_PRESERVING_HERMITE_VARIATIONS.md) ·
[Assignment LP](three_cell_signed_contact_residual_search.py) ·
[Transport and pair rows](three_cell_signed_contact_stationary_numeric.py)


### Numerical test on the representative frontier

The scan uses the retained 5,643-box symmetry-reduced input.
Every solve permits a common signed slack in the winner rows,
so a strictly positive minimum is a candidate stationarity
exclusion. An infeasible base model is recorded separately.
The mean model evaluates the integrated features at the
midpoints of their panel-average enclosures. The range model
allows the features to vary over the whole panel and uses their
lower and upper ranges. Both are floating-point models and
normalize away the disk tail of mass \(e^{-32}\).

| Numerical model | Boxes tested | Base infeasible | Winner or transport exclusions | Survive | Unresolved LP |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(12\times12\) means | 5,643 | 5,593 | 0 | 31 | 19 |
| \(12\times12\) ranges, two price subdivisions | 5,643 | 6 | 0 | 5,632 | 5 |
| \(20\times20\) targeted range replay, three price subdivisions | 35 | 6 | 0 | 29 | 0 |

The targeted run retests the six base failures, the five unresolved
range cases, and the 24 solved range cases closest to a positive
margin. The largest solved range margin was about \(-2.05\cdot
10^{-5}\) in both runs. The large change in base infeasibility
between the mean and range models makes the mean counts unsuitable
as evidence of exclusion. The simplex sanity check returned a
nonpositive margin with each set of stationarity rows. HiGHS
presolve was disabled after the default settings reported that
known feasible control as infeasible.

    .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_projection.py \
      --verify research/plurality-stability/three_cell_signed_contact_projection_verification.json \
      --materialize /tmp/contact-resume.json --d3

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/three_cell_signed_contact_residual_search.py \
      --resume /tmp/contact-resume.json --mode range --price-splits 2 --workers 8 \
      --output /tmp/contact-residual-ranges.json

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/three_cell_signed_contact_residual_search.py \
      --resume /tmp/contact-resume.json --mode range --radial 20 --angular 20 \
      --price-splits 3 --workers 8 --probe /tmp/contact-residual-ranges.json

Use the default mean model and six workers for the first row.
The experiment used Python 3.12.3, python-flint 0.9.0,
NumPy 1.26.4 and SciPy 1.14.1. No positive stationarity margin
justified converting this experiment into a directed certificate.
The shared scalar spectra still allow independent minimizing
residual corrections on different panels and labels. A coupled
panel model would retain the vectors \(\int_{P\cap A_i} R\) and
use the single energy bound on the sum of their squared norms
divided by their label masses, along with orthogonality to the
entire retained Hermite head.
[Numerical run record](three_cell_signed_contact_residual_experiment.json)

## Degreewise coupling and spatially coupled residuals

Write \(e=f-t\). In each chaos, the polarization identity and
Cauchy--Schwarz give
\[
 [W_m(f)+W_m(t)-W_m(e)]^2\le4W_m(f)W_m(t).
\]
For \(s=W_m(t)>0\), this is \(a\ge s[(a+s-v)/(2s)]^2\) in
the two unknown weights \(a=W_m(f)\) and \(v=W_m(e)\). Each
fixed tangent with parameter \(\theta\) supplies the LP row
\[
 (\theta-1)a-\theta v\le s\theta(\theta-1).
\]
If \(s=0\), the constraint is \(a=v\).

The exact stability formula for \(T\) gives the odd weights from
\(3(1+2^{-m})[z^m]\arcsin(z)/(4\pi)\), and the positive even
weights from \(3(1-2^{-m})[z^m]\arcsin^2(z)/(4\pi^2)\).
The series coefficients on each parity obey
\(c_m=(m-2)^2c_{m-2}/(m(m-1))\), starting with \(c_1=1\)
for \(\arcsin\) and \(c_2=1\) for its square. These follow from
the differential equations
\((1-z^2)u''-zu'=0\) and \((1-z^2)v''-zv'=2\), respectively.
The LP uses the resulting weights through degree twelve.
It maps nine equally spaced parameters on \([-1,1]\) to
signed quadratic slope samples scaled to the degree's
maximum overlap, and includes the slopes \(\pm1\).
[Exact simplex stability](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)

The previous numerical program allocated four linking equalities
without filling their coefficients. The current program includes
the two exact head weights, the \(r^2\) energy link, and the
scaled slope link. It retains switches to reproduce the unlinked
model and isolate the degreewise tangents.

### A coupled finite-panel conic relaxation

Use the absolute residual \(F=(I-P)f\), \(R=T_rF\), where
\(P\) projects through degree two, and let \(p_C=\gamma(C)\).
The assignment masses and residual integrals are
\[
 m_{Ci}=\gamma(C\cap A_i),\qquad z_{Ci}=\int_{C\cap A_i}R\,d\gamma .
\]
They satisfy \(\sum_i m_{Ci}=p_C\), \(\sum_C m_{Ci}=1/3\), and
\(\sum_j(z_{Ci})_j=0\). Introduce charges \(q_{Ci}\) with
\(\|z_{Ci}\|^2\le m_{Ci}q_{Ci}\) and \(\sum_{Ci}q_{Ci}\le E\).
The inequality follows by Cauchy--Schwarz on the assigned subset
and is a rotated second-order cone, including \(m_{Ci}=0\).
The exact overlap matrix \(O_{ij}=\sum_C(z_{Ci})_j\) is
\(\langle F_i,T_rF_j\rangle\). It is symmetric positive
semidefinite on the centered label plane and has trace
\(B=S_r(T)-1/3-rW_1(f)-r^2W_2(f)\) at a right contact.
On every label contrast \(v=\mathbf e_i-\mathbf e_j\), its
directional perspective bound is
\[
 \sum_{C,k}\frac{|v\cdot z_{Ck}|^2}{m_{Ck}}
 \le r^3v^{\mathsf T}Ov .
\]
It follows from \(T_r^2\preceq r^3T_r\) on the tail. The
absolute spectrum retains \(M=\|F\|^2\), \(B\), and
\(E=\|R\|^2\), together with the target slope and certified
anchors. In the aggregate omitted spectrum, Cauchy--Schwarz
also gives \(B_{\infty}^2\le M_{\infty}E_{\infty}\).

For the integrated winner row let \(H\) be the vector of the five
nonconstant head Hermites and write \(\bar H_C=\mathbb E[H\mid C]\).
The centered moment
\(d_{Ci}=\int_{C\cap A_i}(H-\bar H_C)\,d\gamma\) obeys
\[
 \|\operatorname{Cov}(H\mid C)^{-1/2}d_{Ci}\|^2
       \le m_{Ci}(p_C-m_{Ci}).
\]
This follows by projecting the centered indicator within the
panel. In particular it applies on the unbounded panels. The
moments \(m_{Ci}\bar H_C+d_{Ci}\) sum to the proposed head.
Write \(c\) for the smoothed absolute head coefficient contrast
between a proposed winner \(i\) and its competitor \(j\). The
integrated head contrast is \(m_{Ci}(c\cdot\bar H_C)+c\cdot d_{Ci}\).
For \(l\le a=c\cdot\bar H_C\le u\), the first term has the
two affine upper bounds \(u m_{Ci}\) and
\(l m_{Ci}+p_C(a-l)\). The second has the upper bound
\(\bar c\cdot d_{Ci}+D\sqrt{m_{Ci}(p_C-m_{Ci})}\), where
\(\bar c\) is the box center and \(D\) bounds
\(\|\operatorname{Cov}(H\mid C)^{1/2}(c-\bar c)\|\).
The square root has a cone representation. Use both affine
bounds in the winner row after adding the actual contrast of
\(z_{Ci}\). The price products \(m_{Ci}\beta_j\) use the
McCormick inequalities and their exact sums over panels,
assigned labels, and price labels. Thus the same centered
prices and residual variables enter all the inequalities.

### Mehler linkage and Gram bounds

Define \(Q_C=(I-P)1_C\),
\(v_{Cj}=\langle Q_C,F_j\rangle\), and
\(s_{Cj}=\sum_i(z_{Ci})_j\). The first quantity is
\(m_{Cj}-\langle P1_C,f_j\rangle\). The second obeys the
self-adjoint identity
\[
 s_{Cj}=\langle T_rQ_C,F_j\rangle
       =\sum_D\int_{D\cap A_j} T_r1_C\,d\gamma
          -\langle T_rP1_C,f_j\rangle .                     \tag{SL}
\]
For \(C\) a rectangle, the smoothed indicator is a product of
two conditional normal interval probabilities. The program
precomputes its minimum and maximum on each source rectangle
\(D\). Multiply their bounds by the same \(m_{Dj}\) and sum over
\(D\) to constrain the first term in (SL). The complete
Gaussian quantile grid includes the unbounded panels.

To retain joint information across panels, put
\[
 K_a(C,D)=\langle1_C,T_a1_D\rangle,\qquad
 J_{C\ell}=\langle1_C,H_\ell\rangle,\qquad
 G_a=K_a-J\operatorname{diag}(a^{|\ell|})J^{\mathsf T},
\]
including the constant Hermite in \(J\). Here
\(K_1=\operatorname{diag}(p_C)\), since the panels form a
partition. These matrices are Gram matrices of the projected
panels at correlations \(1,r,r^2\). The Gram of the combined
family \((Q_C,T_rQ_C)_C\) is
\(\mathcal G=\left(\begin{smallmatrix}G_1&G_r\\G_r&G_{r^2}\end{smallmatrix}\right)\).
Bessel's inequality and the corresponding individual tests give
\[
 \left\|\mathcal G^{-1/2}\binom v s\right\|_F^2\le M,\qquad
 \|G_r^{-1/2}s\|_F^2\le B,\qquad
 \|G_1^{-1/2}s\|_F^2\le E.
\]
Inverse roots here act on the range. For example, the middle
bound tests \(T_{\sqrt r}F_j\) against \(T_{\sqrt r}Q_C\).
The last tests \(R_j\) against \(Q_C\), using its exact
orthogonality to the finite Hermite head. No representative-point
equality for \(R\) is needed. The numerical model drops
unresolved small Gram eigenmodes and checks the cone constraints
on the retained whitened rows.

These conditions constrain the aggregate residual for every
panel using the same assignment masses, spectral budget, and
label-conditional integral variables. Spatial variation of the
residual within a panel can still leave different distributions
with the same aggregate data. The conic model is a finite
necessary relaxation before numerical evaluation.
[Panel tables](three_cell_signed_contact_panel_kernel.py) ·
[Coupled conic program](three_cell_signed_contact_coupled.py)

### Numerical comparison

Each run uses the 5,643 representative boxes from the same
materialized receipt. The LP rows below use \(12\times12\)
polar panels and two price subdivisions. The full SOCP runs
use Cartesian quantile grids and include both kinds of Mehler
linkage. The LP uses both spectra. The first conic prototype
uses the absolute one, so the SOCP comparison removes only
its kernel constraints while keeping its other rows fixed.

| Numerical model | Boxes tested | Base infeasible | Survive | Unresolved |
| --- | ---: | ---: | ---: | ---: |
| Shared-energy LP, omitted links reproduced | 5,643 | 6 | 5,634 | 3 |
| LP with the four exact links | 5,643 | 6 | 5,621 | 16 |
| LP with links and degreewise tangents | 5,643 | 6 | 5,619 | 18 |
| Linked SOCP, \(4\times4\) | 5,643 | 135 | 5,432 | 76 |
| Linked SOCP, \(6\times6\) | 5,643 | 1,061 | 4,385 | 197 |

Neither LP addition creates a winner exclusion. Across the
5,603 boxes solved as survivors by the linked LPs with and
without tangents, no margin changed by more than \(7.11\cdot
10^{-9}\). A \(20\times20\) targeted replay with three price
subdivisions resolved all 18 outstanding tangent LPs as
survivors. The best solved margin stayed near \(-2.05\cdot
10^{-5}\).

Removing kernel linkage makes 128 of the 135 flagged
\(4\times4\) boxes and 942 of the 1,061 flagged \(6\times6\)
boxes numerically feasible in the same absolute SOCP.
The flags are base infeasibilities with free winner slack.
They arise from the assignment and residual consistency
constraints. The simplex control passes with kernel linkage
at \(3\times3\), \(4\times4\), \(6\times6\), and \(7\times7\).

A separate numerical margin replaces the two kernel range
bounds by bounds padded by \(p_C\delta\), and adds \(\delta\)
to the joint \(M\) and weighted \(B\) kernel cone budgets.
Minimize \(\delta\ge0\) with winner rows omitted. At
\(4\times4\), 117 flagged boxes have positive solved slack,
with values between \(6.79\cdot10^{-5}\) and \(0.04214\).
The remaining 18 slack solves are unresolved. At \(6\times6\),
263 flagged boxes have positive solved slack, from
\(7.21\cdot10^{-5}\) to \(0.10729\). Of these, 260 also pass
the no-link control. The other 798 slack solves did not meet
the solver acceptance criteria. These tests use floating kernel
integrals, whitening and conic duals. The certified frontier
remains 5,643 boxes.

The eight largest coarse slack examples also have numerical
infeasibility rays that remain separated after projection onto
the dual cones. For a primal system \(Ax+s=b\) with \(s\) in
the product cone and all actual variable coordinates bounded
by 1, any dual-cone vector \(y\) with
\(b^{\mathsf T}y+\|A^{\mathsf T}y\|_1<0\) rules out that
system. This test permits a residual affine defect in the dual
ray. The stored probe evaluates this inequality in floating
point. Directed verification would enclose the panel
coefficients and certify any fixed whitening matrix \(W\)
using a bound on \(WGW^{\mathsf T}\), which avoids directed
eigenvector computation.

Use the same materialized receipt as in the preceding section.
The prototype uses Clarabel 0.11.1. Install it into an ignored
local directory and point the solver at that directory.

    .venv/bin/python -m pip install --target .scratch/pis-conic-deps --no-deps clarabel==0.11.1

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/three_cell_signed_contact_residual_search.py \
      --resume /tmp/contact-resume.json --mode range --price-splits 2 --workers 8 \
      --output /tmp/contact-degree-coupled.json

    PYTHONPATH=.scratch/pis-conic-deps OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/three_cell_signed_contact_coupled.py \
      --resume /tmp/contact-resume.json --bins 6 --workers 12 \
      --output /tmp/contact-conic-six.json

Rerun the last command using `--probe /tmp/contact-conic-six.json`
and a different output path to revisit its flagged boxes. Add
`--kernel none` for the no-link control or `--kernel-slack`
for the padded-kernel margin. Use `--bins 4` in the full scan
and in its probes for the coarser series. For the LP controls,
use `--spectral-tangents 0` and also `--no-spectral-links`
to reproduce the earlier omitted-link configuration.

On the targeted 48-box set, the \(6\times6\) conic model
reports 6 base failures with neither kernel restriction,
19 with kernel ranges alone, 10 with both Gram tests alone,
and 31 with all three restrictions. Of the 31, 22 are solved
as feasible by the no-link control. The selected paths and
largest numerical margins are retained with the run summaries.
[Experiment record](three_cell_signed_contact_coupled_experiment.json)

## Local quadratic Mehler coupling

Fix a source panel \(D\) of mass \(p\) and a target panel \(C\).
Write \(k_C=T_r1_C\), \(h=H-\mathbb E_DH\), and
\[
 k_C=\mu+a^{\mathsf T}h+\varepsilon,\qquad
 \Sigma=\mathbb E_D[hh^{\mathsf T}],\qquad
 \sigma^2=\mathbb E_D[\varepsilon^2].
\]
The regression coefficients solve
\(\Sigma a=\mathbb E_D[h k_C]\). The residual is orthogonal to
both \(h\) and constants. For \(B=D\cap A_j\), let
\(m=\gamma(B)\), \(d=\int_B h\,d\gamma\), and
\(u=\int_B k_C\,d\gamma\).
In conditional \(L^2(D)\), the centered indicator
\(1_B-m/p\) has squared norm \(m(p-m)/p^2\).
Its projection onto \(h\) has squared norm
\(d^{\mathsf T}\Sigma^{-1}d/p^2\). Testing the orthogonal
remainder against \(\varepsilon\) proves
\[
 |u-\mu m-a^{\mathsf T}d|^2
 \le \sigma^2\bigl[m(p-m)-d^{\mathsf T}\Sigma^{-1}d\bigr].
\]
The covariance is positive definite since a nonconstant
quadratic polynomial cannot be constant on the interior of a
rectangle of positive Gaussian mass.

For each source panel and label, use standardized reconstruction
errors with a shared upper bound on their absolute values. One
cone shares the remaining variance between that bound and the
five Hermite deviations. This implements all the scalar
inequalities. The directed model divides by an upper bound on
the regression standard deviation, preserving validity and
avoiding ill-conditioned cones in the raw kernel coordinates.
It uses exact Arb regression enclosures. The centered errors
sum to zero over labels, and their standard-deviation weighted
sum over targets is zero. In terms of the kernel flows these
are
\[
 \sum_j u_{CDj}=p_D\mu_{CD},\qquad
 \sum_C u_{CDj}=m_{Dj}.
\]
The sum over sources is the same Mehler-integrated score used
by the previous linked model.

At \(r=3/4\), the reductions of the Gaussian-mass-weighted
aggregate kernel variance are 99.33458%, 99.39488%, 99.41429%
and 99.42294% on the \(4\times4\), \(6\times6\), \(8\times8\)
and \(10\times10\) grids. These figures average over the
source and target panels.

The \(4\times4\) local scan flags 1,494 of 5,643 boxes
numerically. It solves 3,924 as feasible and leaves 225 solver
outcomes unresolved. Among the flags, 1,307 previously solved
as feasible at \(4\times4\), and 379 solved as feasible on
both earlier grids. With the same conservation equations and
only kernel ranges as a control, the matched samples show nine
regression-only flags at \(4\times4\) and 17 at \(6\times6\).
The \(4\times4\) simplex control passes. The \(6\times6\) local
simplex solve remains numerically unresolved under the tighter
solver criteria.

## Directed spatial exclusions

The directed model is a necessary feasibility system for a
balanced right contact. The winner slack is fixed at zero.
The retained rays use the weaker system obtained by omitting
the winner and price rows, so the exclusions follow from
spatial consistency, Parseval and the right-contact spectrum.

The rectangular grid uses exact Gaussian quantile levels.
The one-dimensional bivariate quadrant formula follows by
integrating \(\partial_r\phi_r(x,y)=\partial_x\partial_y\phi_r(x,y)\).
Arb and Acb enclose the resulting finite correlation integral.
Differences of quadrant values give the pair masses, and
independence of the two coordinates gives their rectangle
products. Local Hermite cross moments use integration by parts.
The local kernel products use finite Acb quadrature and enclose
each remaining standard normal tail by its mass. This bound
applies because each smoothed indicator is between zero and one.

For every fixed dyadic whitening map \(W\) and its Gram matrix
\(G\), the checker encloses \(WGW^{\mathsf T}\) and verifies
an upper spectral bound \(\alpha I\) by row sums. It then
charges \(\alpha\) times the original budget in the cone.
This argument gives a rigorous bound on the whitened inner
products without relying on floating eigenvectors.

The program coefficients are enclosed independently of the
solver. If \(Ax+s=b\), with \(s\) in the product cone, then
\(b^{\mathsf T}y=x^{\mathsf T}A^{\mathsf T}y+s^{\mathsf T}y\)
for a dual-cone vector \(y\). Orthant signs and Lorentz
inequalities for the stored integer witnesses are checked in
exact arithmetic. An outward bound
\[
 b^{\mathsf T}y+\sum_k |(A^{\mathsf T}y)_k|<0
\]
is impossible for an actual candidate with all its coordinates
in \([-1,1]\).

For those coordinate bounds, choose perspective charges as the
actual integrals of the squared residual and squared label
contrasts. Both totals are at most \(r^6\cdot2/3<1\). Absolute
and contrast residual integrals are at most one by
Cauchy--Schwarz. Every local Hermite deviation is at most one
by Cauchy--Schwarz and the unit global Hermite norm. The
normalized local reconstruction errors and their shared bound
are at most \(\sqrt{m(p-m)}\le p/2\). The masses and spectral
weights are at most one by balance and Parseval. The omitted
slope is nonnegative and at most \(rS'_r(T)<1\).
The original nine moment coordinates lie in their prescribed
root box inside \([-1,1]^9\). This verifies the correction for
the affine defect without an exact dual equality.

### Retained cone replay

The directed overlay excludes 1,376 distinct boxes from the
5,643-box representative frontier. It includes all eight
original coarse targets. The two nonlocal batches contribute
292 exclusions in union. The local batches certify 323 of
386 selected targets and another 763 of 835 targets. Two of
those local exclusions were already in the nonlocal union,
so local regression contributes 1,084 additional exclusions.

The certified ambient volume removed by this overlay is
\(1943/2097152\) of the original root. The representative
frontier now has 4,267 boxes and ambient volume \(1613/524288\).
The weakest directed upper margin in the retained replay is
below \(-5.88\cdot10^{-10}\) in its normalized ray units.

The existing projected proof materializes the exact parent
input. Then the directed verifier reads the compressed
integer rays and shared dyadic whitening matrices. Replay
does not invoke Clarabel.

    .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_projection.py \
      --verify research/plurality-stability/three_cell_signed_contact_projection_verification.json \
      --materialize /tmp/contact-resume.json --d3

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_coupled.py \
      --resume /tmp/contact-resume.json --verify --workers 8 \
      --materialize /tmp/contact-spatial-resume.json

The materialized spatial receipt can be passed to the existing
signed-contact solver's resume input. Use `--generate` and
the optional Clarabel dependency to propose new integer rays.
The full local numerical scan uses `--kernel local` in the
coupled conic program, and the matched control uses
`--kernel flow`. The point right-contact cover and the
correlation gap remain open.
[Directed verifier](check_three_cell_signed_contact_coupled.py) ·
[Directed panel tables](three_cell_signed_contact_directed_kernel.py) ·
[Directed cone receipt](three_cell_signed_contact_coupled_verification.json.xz)

## Reusing spatial rays on other boxes

The conic rows that depend on the head box lie in the
nonnegative orthant. They bound the nine coordinates and
their fifteen Hermite entries, and place upper chords on
the first two weights. Setting their dual multipliers to
zero preserves dual-cone membership. The remaining rows
give a single affine inequality for every actual right
contact at \(r=3/4\), independent of the box which generated
the ray.

Write the head as \(x=(a,b,d,u_1,u_2,u_3,v_1,v_2,v_3)\),
with centroid matrix \(\left(\begin{smallmatrix}a&b\\b&d\end{smallmatrix}\right)\)
and the two independent quadratic label rows \(u,v\).
The actual first two weights are
\[
 W_1=\tfrac32(a^2+2b^2+d^2),\qquad
 W_2=2\sum_{j=1}^3(u_j^2+u_jv_j+v_j^2).
\]
Substitute these exact functions for the two weight
coordinates in the ray inequality. Enclose the affine
error in every other auxiliary coordinate by its unit
bound. Use directed upper endpoints for the weight
coefficients, since the weights are nonnegative. For each
linear head coefficient use an exact dyadic midpoint and
charge the coefficient uncertainty against the unit bound
of the head coordinate. This gives
\[
 c+\ell\cdot x+\lambda_1W_1(x)+\lambda_2W_2(x)\ \ge\ 0 .
\]
All displayed coefficients in the computed upper expression
are exact rationals. A negative maximum over a box excludes
it. The maximum splits into three one-dimensional
quadratics and three two-dimensional quadratics. Check the
ends or interior vertex in each one-dimensional interval.
In a rectangle check the four edges, and also the interior
stationary point if the quadratic is strictly concave.
The exact rational maximum enters replay.

Applying the original 1,376 rays in this way excludes 222
additional boxes, with no numerical optimization in the
reuse pass. Re-optimizing on certified enclosing rectangles
gives another source of shared rays. The group checker
verifies the entire enclosing rectangle and then checks
containment for every listed frontier leaf. A fresh ray on
an enclosing rectangle can also be reused as a quadratic
bound elsewhere.

The combined replay excludes 264 distinct boxes, with 238
checked by quadratic maxima and 26 by containment. The
64 shared proof groups remove an exact \(87/524288\) of the
original ambient root volume. The point frontier has
4,003 boxes and unresolved representative ambient volume
\(763/262144\). These exclusions retain the hypotheses of
the original spatial proof at \(r=3/4\).

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_reuse.py \
      --resume /tmp/contact-spatial-resume.json \
      --verify research/plurality-stability/three_cell_signed_contact_reuse_verification.json.xz \
      --materialize /tmp/contact-spatial-reuse-resume.json

The input here is the materialized output of the directed
cone replay. The group receipt replays the inherited cover
and keeps shared proof indices when resumed by the existing
search driver.
[Group checker](check_three_cell_signed_contact_reuse.py) ·
[Grouped proof receipt](three_cell_signed_contact_reuse_verification.json.xz)

## Frozen-kernel replay on a correlation band

Keep the conic model and all Gaussian panel coefficients at
\(r_0=3/4\). For a hypothetical right contact at \(r\),
this model still describes the same partition at the frozen
kernel. Its unconditional constraints, including the fixed
anchor comparisons, hold. The three contact rows that require
an adjustment are the stability equality, the slope cap and
the first-weight floor.

Put \(D(s)=S_s(T)-S_s(A)\),
\(h=r-r_0\), and \(z=D'(r)\ge0\). At the contact, \(D(r)=0\).
The slope coefficients in the Hermite series imply
\[
  W_1(A) \ge C(r)+z,\qquad
  C(r)=\frac{2(S_r(T)-1/3)}r-S'_r(T).
\]
Indeed \(rS'_r(A)\ge2(S_r(A)-1/3)-rW_1(A)\). The function
\(C\) is nonincreasing by the nonnegative simplex Hermite
weights and the factors \(2-m\) on degrees \(m\ge2\).
Consequently a box upper bound on \(W_1(A)\) and the upper
endpoint of the band give an upper bound on \(z\).

For equality multiplier \(y_E\) and nonnegative slope and
floor multipliers \(y_S,y_F\), the three frozen rows contribute
\[
 (y_Eh+r_0y_S+y_F)z
 +y_F(C(r)-2473/10000)
 -\int_0^h (r_0y_S+y_Eu)D''(r_0+u)\,du
\]
or more. Here the equality row is \(S_{r_0}(A)-S_{r_0}(T)\).
The proof uses the integral Taylor formulas from \(r_0\) to
\(r\). The derivative remainder is enclosed using the exact
simplex second derivative and
\[
 0\le S_s''(A)\le
 (2/3-\max(0,\inf_I C))\max_{m\ge2}m(m-1)s^{m-2}
\]
on the band \(I\). The maximum over integer degrees follows
from the decreasing successive ratio
\(s(m+1)/(m-1)\). Integrating the positive and negative
parts of the affine coefficient keeps the cancellation
between the equality and slope charges. The costs are
nondecreasing away from the frozen rate on each side, so the
checker evaluates both endpoints. The omitted slope
coordinate has a unit bound at the frozen rate for every
balanced partition, since
\(r_0S'_{r_0}(A)\le(2/3)\max_m m r_0^m=27/32\).

The retained replay excludes 77 of the original spatial
boxes uniformly on \([749/1000,751/1000]\). It reuses the
exact point rays, with no change to the Gaussian quadratures
or whitening matrices. The inherited point subdivisions
have their stated correlation scope. This band certifies the
listed boxes throughout the interval.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_band.py \
      --resume /tmp/contact-resume.json --verify --workers 6

Here the input is again the materialized projected frontier,
before the first spatial cone overlay.
[Band checker](check_three_cell_signed_contact_band.py) ·
[Band witness manifest](three_cell_signed_contact_band_verification.json)

## Signed transfer in the coupled cone model

The optional signed model keeps \(e=f-t\) and its residual
\(F_e=(I-P)e\) on the same spatial assignment as the absolute
model. Agreement with the reference determines \(\|e\|^2\).
The reference score integrals determine the remaining cross
terms through
\[
 \langle e,T_s e\rangle
 = S_s(A)+S_s(T)-2\langle f,T_s t\rangle .
\]
The same relation differentiated at \(r\) links the two
scalar slopes. The mixed model imposes degreewise
Cauchy--Schwarz as an exact cone, including the four weighted
aggregates of the omitted spectrum. It also keeps the exact
linear polarization of the first two weights.

The panel masses and residual score integrals of \(e\) are
differences of the absolute and reference quantities. They
therefore obey the same projected-panel Gram constraints with
the transfer budgets. The local perspective bounds subtract
each assigned slice's integral of \(T_r(I-P)t\) from the
absolute slice integral. The transfer overlap matrix then
bounds the contrast energies as well.

For the reference integration, the model uses \(t_i\),
\(T_s t_i\), and the scaled derivative of \(T_r t_i\).
Each assigned integral is represented as its panel mean
times the mass, a linear fit against available local
moments, and a residual charged to the remaining
conditional variance. The mixed option adds the standardized
Mehler flows to the regressors alongside the five Hermites.
The extra prediction is linked to the existing flow
variables. Orthogonality of the regression residuals is what
allows the predictor and its remainder to share a single
perspective budget. Reference score quadratures and
whitening in this model use floating-point arithmetic.

At \(r=3/4\), the order-32 quadrature with a \(4\times4\)
panel grid flags 640 of the 4,267 boxes in the directed
spatial input as numerically infeasible. It returns numerical
feasibility on 3,306 boxes and an unresolved status on 321.
The matched unsigned model flags 135 boxes on that same
input. Restricting the two outputs to the 4,003 boxes left
by the grouped replay gives:

| Model | Numerically infeasible | Numerically feasible | Solver unresolved |
| --- | ---: | ---: | ---: |
| Unsigned local Mehler | 23 | 3,924 | 56 |
| Signed with mixed local regression | 430 | 3,306 | 267 |

On this frontier 379 signed infeasibility flags correspond
to numerically feasible unsigned solves. Six selected
order-32 dual rays have approximate margins between
\(2.49\times10^{-6}\) and \(7.46\times10^{-6}\).
Some of these six flags become solver-unresolved at other
quadrature orders. Exact-simplex and small box controls
were feasible on both the \(4\times4\) and \(6\times6\)
grids. The screen starts with 4,003 directed survivors. Using the
signed rays in a proof requires enclosures of the
reference-score regressions and their residual covariance.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/three_cell_signed_contact_coupled.py \
      --resume /tmp/contact-spatial-resume.json --bins 4 --degree 12 \
      --kernel local --signed-transfer --signed-kernel-fit \
      --workers 10 --output /tmp/contact-signed-screen.json

[Signed conic model](three_cell_signed_contact_transfer.py) and
[matched floating-point results](three_cell_signed_contact_coupled_experiment.json).

## Shared-spectrum bounds from the spatial rays

Each archived spatial cone ray yields a necessary inequality for the
Hermite spectrum of any balanced planar partition. The calculation uses
the spatial operator at \(r_0=3/4\) and the two proved anchor comparisons.
It applies to a partition with a hypothetical contact at any correlation.

In the cone pairing, keep the three contact rows on the left. With
multipliers \(e,s,f\), their sum is
\[
 e(S_{r_0}(A)-S_{r_0}(T))
 +s r_0(S'_{r_0}(T)-S'_{r_0}(A))
 +f(W_1(A)-2473/10000).
\]
The remaining rows after stripping the box inequalities give a
nonnegative pairing. The directed dual defect bounds the full pairing
from above. Keep its nine linear head terms and its coefficients on
the twelve retained Hermite weights and four spectral tail coordinates.
The head coefficients use exact dyadic midpoints with their interval
errors added to the constant. Because the spectral coordinates are
nonnegative, their directed upper defect coefficients can be moved to
the left. Bound the other defect terms by their absolute upper bounds
using the unit bounds of the spatial model. In particular its frozen
slope coordinate has the unconditional bound \(27/32\).

The resulting inequality has the form
\[
  \sum_{m\ge1}a_m W_m(A)\le b+c\cdot x.
\]
Here \(x\) is the aligned head and \(a_m\) equals
\((e-ms)r_0^m+f\mathbf 1_{m=1}\) minus the spectral defect.
Through degree twelve the latter is the corresponding weight
coefficient. Beyond degree twelve it is a linear combination of
\(1,r_0^m,r_0^{2m},mr_0^m\), obtained by substituting the exact four
tail sums. This representation allows a ray to be applied to a
different moment box. A spatial ray remains valid for this purpose
even when its frozen-rate exclusion fails.

For a candidate right contact at \(r\), use the same nonnegative
weights in all spatial inequalities, the two anchor inequalities,
the stability equality at \(r\), and the one-sided slope inequality at
\(r\). Parseval fixes the total weight at \(2/3\). Keep degrees through
32 and use one tail-mass variable, with lower coefficients on the tail
in every upper inequality. Each exponential and \(mr_0^m\) decreases
beyond the retained degrees, yielding the tail lower bounds used in
the replay.

For nonnegative multipliers \(\lambda_i\) on upper inequalities
\(a_i\cdot w\le b_i+c_i\cdot x\), infeasibility follows from
\[
 \frac23\min_j\sum_i\lambda_i a_{ij}
 > \sum_i\lambda_i b_i+\max_{x\in B}\sum_i\lambda_i c_i\cdot x.
\]
The head maximum uses the combined linear functional on the box
\(B\). The verifier can first bound each correlation constraint on
the interval. It also checks the two stability rows and the slope row
together. If \(\alpha\) is the signed equality multiplier and
\(\beta\) the nonnegative slope multiplier, their common scalar
contribution on degree \(m\) is
\[
 \frac23(\alpha+\beta m)r^m
 -\alpha(S_r(T)-1/3)-\beta r S'_r(T).
\]
An Arb enclosure of its derivative on the band gives a uniform
lower bound from the midpoint value. This preserves cancellation
between the stability and slope terms. The omitted degrees use the
lower bound \(\min(0,\alpha)r_{\max}^{33}\) before multiplication by
\(2/3\), since the slope multiplier is nonnegative. The search uses
floating-point linear programming to propose multipliers. Directed
Gaussian enclosures and dyadic multipliers suffice for replay.

For a rightmost contact, every correlation beyond the contact
gives another upper bound by the simplex on the candidate's
stability. Generation can add such a comparison with
`--upper-anchor`. Each optional anchor is recorded exactly in the
receipt and must exceed the right endpoint of the band and be
less than one. The receipts below use only the proved anchors.

The retained receipts certify the following boxes from the projected
frontier before the spatial cone overlay. The 323 boxes in the
narrower band include all 77 from the frozen-kernel band replay.

| Correlation interval | Boxes excluded throughout the interval |
| --- | ---: |
| \([37/50,19/25]\) | 171 |
| \([749/1000,751/1000]\) | 323 |
| \([79/100,91/100]\) | 154 |

Among the 4,003 boxes left after the grouped point replay, two are
excluded throughout \([749999/1000000,750001/1000000]\). Each claim
concerns only the listed boxes, including at the band endpoints. The
other boxes and the point-only cover retain their earlier scope.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_spectral_export.py \
      --resume /tmp/contact-resume.json \
      --verify research/plurality-stability/three_cell_signed_contact_spectral_export_band_verification.json \
      --workers 4

Replay the narrower or higher band using its receipt with the same resume file.
For the two remaining boxes, use `/tmp/contact-spatial-reuse-resume.json`
and the grouped-frontier receipt. The resume files identify the
coordinate boxes. The shared-spectrum verifier checks their exclusion
at the stated correlations directly.

The higher band uses the common paths from trial bands around
\(4/5\), \(17/20\), and \(9/10\). Among 175 common paths, 152 had a
trial witness that already verified on the full band. Reoptimizing
the common spectrum dual gave two more uniform witnesses. All 154
separations replay directly over the full interval and use the
original proved anchors.
[Spectral export checker](check_three_cell_signed_contact_spectral_export.py) ·
[Band receipt](three_cell_signed_contact_spectral_export_band_verification.json) ·
[Narrower band receipt](three_cell_signed_contact_spectral_export_narrow_verification.json) ·
[Higher band receipt](three_cell_signed_contact_spectral_export_high_verification.json) ·
[Grouped-frontier receipt](three_cell_signed_contact_spectral_export_reuse_verification.json)

## Fresh spatial cones with a variable contact correlation

The shared-spectrum LP was rerun on the coordinates of the 4,003
boxes remaining after the grouped point replay. It gave zero
directed exclusions at each of \(4/5,17/20,9/10\), both with the
proved anchors alone and with conditional anchors
\(23/25,19/20,49/50\). For example, the run at \(4/5\) is

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_spectral_export.py \
      --resume /tmp/contact-spatial-reuse-resume.json \
      --generate /tmp/contact-conditional-80.json --interval 4/5 4/5 \
      --upper-anchor 23/25 --upper-anchor 19/20 --upper-anchor 49/50 --workers 4

Omit the three `--upper-anchor` arguments for the matched proved-anchor
run. A stronger screen tied \(W_1,W_2\) to the same quadratic head
used by the spatial inequalities, kept 64 explicit degrees and
used the 16 top-ranked archived sources per box. With the conditional
anchors \(r+1/100,r+3/100,19/20,49/50\), it found no directed
exclusion at these three correlations. At \(4/5\) one box reached
the eight-iteration limit of the numerical quadratic search. At
\(3/4\) the stronger screen reproduced the two known exclusions.
These are scope checks on the archived rays and the specified
searches.

The fresh cone keeps the local regression and Mehler coefficients
at \(r_0=3/4\) and substitutes target-correlation constraints for
the three frozen contact rows. For a truncation degree \(M\),
keep \(W_1,\ldots,W_M\) and
\(\tau=\sum_{m>M}W_m\). The four coarse spectral aggregates of the
frozen model share these same variables. The omitted mass is
\(\tau\), and the omitted stability, squared stability operator and
scaled slope contributions at \(r_0\) are between zero and
\[
 \tau r_0^{M+1},\qquad
 \tau r_0^{2(M+1)},\qquad
 \tau(M+1)r_0^{M+1},
\]
respectively, by monotonicity on the omitted degrees. The
target stability equality lies between the retained sum
\(\sum_{m\le M} r^m W_m\) and that sum plus \(\tau r^{M+1}\).
The target slope cap and the anchor upper bounds use the retained
sums, since all omitted terms are nonnegative. At a right contact
the first weight also satisfies \(W_1\ge C(r)\).

For a fixed certificate, let \(P(r)\) be the sum of the four target
rows with their cone multipliers. These are the two stability
bounds, the slope cap and the first-weight floor. All other rows
stay fixed over the band. At its midpoint, the dual defect on
the nonnegative weights and \(\tau\) is bounded by \(2/3\) times
its largest spectral coefficient. The remaining defect terms
use the unit bounds from the spatial model. To extend this
bound, add \(\tfrac12|I|\sup_I |P'|\). Differentiating the four
rows gives a constant term and one coefficient per spectral
coordinate. For either sign of \(P'\), let \(g_m\) be the directed
upper coefficients and let \(g_*\) be their maximum beyond degree
two, including the tail. Parseval bounds the spectral part by
\[
 \frac23g_*+(g_1-g_*)W_1+(g_2-g_*)W_2.
\]
Both low weights are exact quadratics of the aligned head, so
the box maximum uses the same separable quadratic maximization
as the grouped replay. This keeps the cancellations among the
four target rows and the dependence on the actual moment box.

The local \(4\times4\) cone kept 48 explicit degrees and was
reoptimized on 16 selected boxes at each target. The matched
counts with the proved anchors and with the conditional anchors
above both were \(0,1,1\) at \(4/5,17/20,9/10\). The two
witnesses use the same moment box, with path
`011021011120503171300111210011210111210011`. Both ordinary
right-contact witnesses extend to bands using only the proved
anchors.

| Band | Upper dual bound, rounded upwards |
| --- | ---: |
| \([849/1000,851/1000]\) | \(-3.6180\times10^{-9}\) |
| \([1799/2000,1801/2000]\) | \(-1.8250\times10^{-9}\) |

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_parametric_cone.py \
      --resume /tmp/contact-spatial-reuse-resume.json --verify

The receipt also records the 16 paths and conditional anchor
settings at each point. To rerun a screen, pass the target as
both `--interval` endpoints and each recorded path as a `--path`
argument, with `--generate` and the desired `--upper-anchor`
arguments. Generation uses Clarabel and the replay uses the
directed spatial coefficients and integer rays. The two bands
exclude the stated box without any inherited pointwise exclusions.
[Parametric cone checker](check_three_cell_signed_contact_parametric_cone.py) ·
[Two-band receipt](three_cell_signed_contact_parametric_cone_verification.json.xz)

## Complete moment-root frontier on a correlation band

The interval verifier starts from the original nine-coordinate moment
root in the linear centroid gauge. Each internal node bisects one
coordinate at its exact rational midpoint. Replay reconstructs both
children and checks a uniform proof or an unresolved status at every
leaf. The point search supplies split directions during generation.
Its exclusions and its symmetry discards are absent from interval
replay. A final merge of unresolved siblings preserves both the
unresolved volume and the representative-wedge volume.

For \(r\in[l,u]\), the directed centroid test uses the first-weight
floor \(C(u)\), where \(C(r)=2(S_r(T)-1/3)/r-S'_r(T)\). This replaces
the point floor \(2473/10000\). The centroid support, covariance and
projected second-moment tests use their rate-independent inequalities.
The spatial leaves replay the shared-spectrum witnesses directly on
the reconstructed boxes at the specified interval. Neither the priced
point exclusions nor the point local-regret radius enters this cover.

The optional spectral bank writes the uniform contact and anchor
constraints as \(Aw\le b\), with nonnegative weights of total mass
\(2/3\). For a low-degree direction \(v\) and a nonnegative rational
multiplier \(\lambda\), the necessary lower bound is
\[
 v\cdot w\ge \frac23\min_j(v+A^{\mathsf T}\lambda)_j-\lambda\cdot b.
\]
The verifier compares this with the exact maximum of the same low
weight functional on the moment box. A bank with extra upper
anchors applies to rightmost contacts whose stability at those
anchors is bounded by the simplex. The retained experiment supplies
six upper anchors, from \(19/25\) to \(49/50\), and obtains zero
conditional-only prunes.

On \([749/1000,751/1000]\) the complete tree has 113,183 leaves.

| Leaf status | Count |
| --- | ---: |
| Uniform centroid exclusion | 44,821 |
| Uniform quadratic exclusion | 26,283 |
| Uniform projected exclusion | 22,529 |
| Uniform spatial exclusion | 323 |
| Unresolved | 19,227 |

The excluded fraction of the full ambient root is
\(261798947/268435456\), about 97.53%. Of the remaining boxes,
2,336 intersect the simultaneous \(D_3\) representative wedge.
The complete root counts include the boxes outside that wedge.
The unresolved status leaves open whether a box contains moments
of a right-contact maximizer.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_band_frontier.py \
      --verify --materialize /tmp/contact-band-frontier.json.xz

Generation uses the projected `--split-guide /tmp/contact-resume.json`,
`--interval 749/1000 751/1000`, `--spatial`, `--extra-depth 1` and
`--refine-before 23`, with the upper-anchor list in the receipt.
The verifier uses the retained tree and spatial witness bank. The
optional materialization reconstructs the exact unresolved boxes.
[Full-root band checker](check_three_cell_signed_contact_band_frontier.py) ·
[Full-root band receipt](three_cell_signed_contact_band_frontier_verification.json.xz)

### Higher-band full-root tests

The same full-root replay covers \([849/1000,851/1000]\)
and \([1799/2000,1801/2000]\), using the high-band spatial ray
bank and no extra subdivisions. Each band has 77,960
uniform exclusions and 20,253 unresolved leaves, including
2,516 that intersect the \(D_3\) representative wedge.
The uniform exclusions cover \(71848495/134217728\) of
the original moment root. The 154 directly rechecked
spatial leaves contribute \(287/2097152\) of that root.
The previously certified fresh-cone box near each band
center remains unresolved in these tree replays.

The conditional upper anchors are
\(0.86,0.88,0.95,0.98\) for the lower band and
\(0.91,0.93,0.95,0.98\) for the higher one.
They give zero conditional-only exclusions in either
tree. Generation uses the original split guide with
`--spatial high --extra-depth 0` and the recorded anchors.
Replay accepts either of the following files as the
argument to `--verify`.
[Band near 0.85](three_cell_signed_contact_band_frontier_85_verification.json.xz) ·
[Band near 0.90](three_cell_signed_contact_band_frontier_90_verification.json.xz)

## Directed reference regression on one bounded panel

The rectangle \([0,\Phi^{-1}(3/4)]^2\) of the \(4\times4\)
quantile grid admits a directed signed-input check at
\(r_0=3/4\). It encloses the conditional means and covariance
of seven reference features for the first label, together
with their cross covariance against the five local Hermites
and the first fifteen raw Mehler panel probabilities.
The reference features are the sector indicator, its OU
scores at \(1/2,9/16,1731/2500,3/4\), the derivative of
the frozen score multiplied by \(3/4\), and the frozen
score of the next label.

For thresholds \(u,v\) in the two inward normals of the
sector, its OU score is the bivariate Gaussian cdf at
correlation \(1/2\). The correlation derivative of a
bivariate Gaussian density \(\phi_t(u,v)\) equals
\(\partial_u\partial_v\phi_t(u,v)\), as follows from its
Fourier transform. Integrating over the lower quadrant
gives the cdf as \(\Phi(u)\Phi(v)+\int_0^{1/2}\phi_t(u,v)\,dt\).
The scaled score slope follows by differentiating the
thresholds and using the Gaussian conditional cdf for
each coordinate partial.
[Plackett's reduction formula](https://doi.org/10.1093/biomet/41.3-4.351)

An \(n\)-point Gauss--Legendre rule on \([-1,1]\) is exact
through degree \(2n-1\). If the integrand is analytic and
bounded by \(M\) on the disk of radius 2, the Taylor tail
after degree \(2n-1\) is at most \(2M\,2^{-2n}\) on the
interval. The integral and the quadrature each have total
mass two. The error is at most \(8M\,2^{-2n}\) in one
variable and \(32M\,2^{-2n}\) for the tensor rule with
the same bound on the product of disks. For the cdf
integral use \(t=(z+1)/4\), so \(|t|\le3/4\) and
\(|1-t^2|\ge7/16\) on that disk. The outer analytic
bounds use the estimate
\(\lvert\Phi(a+ib)\rvert\le1+|b|\exp(b^2/2)/\sqrt{2\pi}\),
by integrating the density vertically from the real axis.
The real-coordinate quadratic is nonnegative in the
cdf integral at real \(t\), which bounds its analytic
continuation in the thresholds using their imaginary parts.
For products involving the sector indicator, split the
rectangle at \(x=\Phi^{-1}(3/4)/\sqrt3\). Integrate to
\(y=\sqrt3x\) on the first strip and to the panel top on
the second. The reference-square maps and Jacobians
are polynomial on these two patches.

The checker subtracts the conditional means and solves
the five-Hermite normal equations in Arb. The largest
entrywise radius is below \(5.32\times10^{-16}\) for the
residual covariance after this regression. All entries
overlap a second directed configuration at 128 bits and
orders 37 and 41.

    .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_transfer_panel.py \
      --precision 112 --order 34 --score-order 38

This replay covers the stated bounded panel and the
Hermite regression. The grid extension follows below.
[Directed panel checker](check_three_cell_signed_contact_transfer_panel.py)

## Directed reference regression on all quantile panels

The full \(4\times4\) grid has 16 source panels and three
choices of the distinguished label. Each panel lies in one
closed coordinate quadrant. For negative \(x\) the reference
label is fixed by the sign of \(y\). For positive \(x\) the
label changes at \(|y|=\sqrt3x\). Split the rectangle at the
two ordinate values divided by \(\sqrt3\). The intersection
with each sector becomes strips with affine vertical bounds,
so the polynomial square maps and analytic quadrature
bounds of the bounded-panel check apply.

Clip unbounded panels at coordinate magnitude 11. For each
discarded coordinate face, the one-sided Gaussian probability
is \(\overline\Phi(11)\), and the integral of \(x^2+y^2\)
on that face is \(11\phi(11)+2\overline\Phi(11)\).
Use the union bound if two faces are present. Each reference
score and each Mehler panel probability is bounded by one.
The scaled final score derivative is bounded by
\(2\phi(1)/(1-r_0^2)<2\). The centered Hermites in the
cross moments are bounded by \(2+\max_j|\bar H_j|+x^2+y^2\).
There is at most one Hermite per integrated product.
These estimates bound all clipped tails. In the inner
bivariate cdf quadrature at real thresholds \(u,v\)
the exponent is
\(- (u+v)^2/[4(1+t)]-(u-v)^2/[4(1-t)]\).
On its complex integration disk \(|t|\le3/4\) both
reciprocals have positive real part, which gives a
uniform inner error even at the outermost tiles.

For the mixed fit, use the exact conditional centered
Gram \(G_D\) of five Hermites and fifteen raw Mehler
functions. Let \(J_D\) be their cross covariance with
the seven reference features and \(C_D\) the reference
covariance. Enclose \(B=G_D^{-1}J_D\) by an Arb solve.
For a fixed dyadic midpoint \(B_0\) put \(E=J_D-G_DB_0\).
The residual covariance is computed by the identity
\[
  C_D-J_D^\top B
    =C_D-J_D^\top B_0-B_0^\top E-E^\top(B-B_0),
\]
which leaves the remaining fit uncertainty in the last
term. The 48-case directed replay gives maximum radii
below \(3.05\times10^{-22}\) for the means and
\(3.79\times10^{-16}\) for the full mixed residual
covariances. The independent floating quadrature at
order 48 differs by less than \(1.73\times10^{-14}\)
on its recorded input quantities. Four unbounded cases
also had all entries overlap in a second directed
configuration at precision 144 with a wider tail cutoff.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_transfer_grid.py \
      --workers 8 --mixed --compare-order 48

These are the directed input enclosures used by the
[signed cone replay at three quarters](#directed-signed-transfer-exclusions-at-three-quarters).
[Grid checker](check_three_cell_signed_contact_transfer_grid.py) ·
[Input regression replay](three_cell_signed_contact_transfer_grid_verification.json)

## A matched pilot for label and two-scale Gram constraints

In a panel \(D\) of mass \(p_D\), include the constant
and any finite set of whitened centered local tests.
Let \(V_D\) be the matrix of assigned moments and \(m_D\)
the three assigned masses. Orthogonality of the label
indicators gives the affine positive semidefinite constraint
\[
 \begin{pmatrix}
  p_D I& V_D\\ V_D^\top&\operatorname{diag}(m_D)
 \end{pmatrix}\succeq 0 .
\]
Since the label sum projects to the constant, the block
annihilates \((-e_0,\mathbf1)\), with \(e_0\) the constant
coordinate. Restrict its label columns and rows to
\(\mathbf1^\perp\). This removes the redundant label
direction without losing a constraint. The pilot uses
five Hermite coordinates and the three largest covariance
modes of the standardized local Mehler residuals, jointly
whitened. Its semidefinite blocks are at most \(11\times 11\).

The second kernel uses \(q_2=9/10\) with the original
\(q_1=3/4\), and \(q_0=1\). If \(P\) projects onto
degrees zero through two and \(Q_C=(I-P)1_C\),
then the joint projection Gram between the test families
at the three scales is
\[
 \mathsf K_{aC,bD}=
  \langle Q_C,T_{q_aq_b}Q_D\rangle .
\]
The three blocks of assigned moments refer to
\(T_{q_a}Q_C\) for the same panel assignments and the
same five Hermite moments. For \(q_2\) use the local
regression prediction from those assignments, with
remaining conditional standard deviation bounded
by the shared perspective variable on the source
panel. Intersect with the exact pointwise kernel ranges.
The two-kernel control applies the projection bound
separately for \((1,q_1)\) and \((1,q_2)\).
The shared model also uses the joint block above.
Its trace bound is the same residual mass
\(2/3-W_1-W_2\).

The two runs used the grouped \(3/4\) frontier,
a \(4\times4\) grid, and twelve explicit Hermite
degrees. Each run selected sixteen paths. The
absolute run sampled eight historical signed flags
and eight feasible cases. The signed run sampled
eight historical unresolved cases and eight feasible
cases. At the same precision on the same boxes,
the five variants returned the following floating-point
statuses in the signed run.

| Variant | Infeasible flag | Feasible | Solver unresolved |
| --- | ---: | ---: | ---: |
| Single kernel | 0 | 8 | 8 |
| Single kernel with local label PSD | 0 | 7 | 9 |
| Two separate kernel Grams | 6 | 8 | 2 |
| Shared two-kernel Gram | 7 | 8 | 1 |
| Shared two-kernel Gram with local label PSD | 0 | 7 | 9 |

The seven shared-Gram flags all came from unresolved
single-kernel solves. Two had also been unresolved
with separate Grams, and one separate-Gram flag
became unresolved after imposing the shared Gram.
No variant flagged a box in the absolute run.
Every variant passed its simplex control.
These statuses identify a probe for directed two-scale
replay. They supply no new point exclusions. The local
semidefinite blocks provided no positive flag in this
pilot.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/three_cell_signed_contact_multiscale_probe.py \
      --resume /tmp/contact-spatial-reuse-resume.json \
      --selection research/plurality-stability/three_cell_signed_contact_multiscale_experiment.json \
      --signed --output /tmp/contact-two-scale-signed.json

Omit the signed option to replay the absolute run.
Both use Clarabel 0.11.1 with the semidefinite cone
enabled. The per-box results store the exact
selection and numerical statuses.
[Multiscale probe](three_cell_signed_contact_multiscale_probe.py) ·
[Matched numerical results](three_cell_signed_contact_multiscale_experiment.json)

### An angular anchor row in the same assignment

For a fixed lower anchor and chord as in (AC9), write \(K\)
for its positive spectral operator and \(k_n\) for its
degree-\(n\) multiplier. For each retained angular mode \(m\),
chirality \(\epsilon\), and reference label \(j\), include
the real and imaginary parts of
\(\Psi_{m,\epsilon,j}=K\Pi_m^{\rm ang}1_{T^\epsilon_j}\)
among the panel test functions. With
\(V_{D,m,\epsilon,j,i}=\langle\Psi_{m,\epsilon,j},1_{A_i}\rangle_D\),
the coefficient in (AC9) is exactly
\[
  \widehat H^\epsilon_m=-\sum_D\sum_i V_{D,m,\epsilon,i,i}.
\]
Thus the same local assignment and label Gram can carry
the angular information. If \(\mathscr I\) is a finite set
of mode and chirality pairs with \(\tau_m>0\), its extra
cone row is the quadratic perspective
\[
  \sum_{(m,\epsilon)\in\mathscr I}
  \frac{\left|\sum_D\sum_i V_{D,m,\epsilon,i,i}\right|^2}{\tau_m}
       \le E_K,\qquad
  E_K=\sum_{n\ge1} k_n W_n(A).
\]
Use the common absolute spectrum also used in the contact
and spatial constraints. Above its explicit head, the
omitted nonnegative \(K\)-energy is at most the tail mass
times an upper bound on the multiplier there, found by
bounding its exponential and degree-weighted exponential
terms. The formula requires the cross covariances of the
angular tests with the existing local features. Those
covariances and this angular row were outside the
two-kernel pilot.
[Rotation and reflection bounds (AC9)](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md#simultaneous-rotation-and-reflection-cuts)

## Directed signed-transfer exclusions at three quarters

The signed-transfer cone excludes four depth-20 moment boxes
at \(r_0=3/4\). These boxes are leaves of the grouped point
frontier. The replay uses the 48 directed reference tables
and the twelve explicit Hermite degrees. It uses no winner
or price-product rows. Its only head caps are the previously
proved scalar moment support bounds, recomputed from the
exact quota trials in the receipt.

For a source panel \(D\), center the five Hermites and
the first fifteen smoothed target-panel indicators in the
conditional Gaussian measure. Normalize the Hermites and
then the Mehler residuals after projection onto the Hermites.
The two blocks are orthonormal and orthogonal to each other.
If \(F\) is the seven-component signed reference vector,
subtract its mean and its projection onto both blocks.
Write \(C_{\rm res}\) for the residual covariance and use
a lower triangular factor \(L\) of
\(C_{\rm res}+2^{-32}I\). The covariance of the residual
after multiplication by \(L^{-1}\) is bounded above by
\(I\). Each factor is enclosed by directed Cholesky
recursion. A fixed dyadic triangular preconditioner first
normalizes the exact matrix. Positive pivots of the
preconditioned matrix certify the resulting factor.

Let \(p=\gamma(D)\), \(m=\gamma(D\cap A_i)\), and let
\(h,k,\eta\) be the unnormalized integrals of these three
blocks over \(D\cap A_i\). Their combined conditional Gram
is bounded above by the identity. Applying its projection
bound to \(1_{A_i}-m/p\) in \(D\) gives the shared constraint
\[
  \|h\|^2+\|k\|^2+\|\eta\|^2\le m(p-m).
\]
The regression therefore expresses the signed score flows
and the Mehler target flows using the same slice mass and
moments. Centering fixes the third label's kernel residual
from the other two. The exact sum of the target probabilities
fixes the final target flow. All three labels retain their
own pointwise kernel-range inequalities. Target totals are
linked by self-adjointness to the panel integrals of the
candidate scores. The signed norm, energy, anchor and slope
constraints, the degreewise Cauchy bounds, and the shifted
residual charges then follow from the
[signed transfer identities](#signed-transfer-in-the-coupled-cone-model).

For the dual replay, a candidate realizes the ordinary
auxiliaries in \([-1,1]\). The signed spectral entries
are bounded by \(2\) by Parseval. The omitted scaled-slope
entry obeys the smaller bound
\(2\cdot13(3/4)^{13}<1\), since \(m(3/4)^m\) decreases
for \(m\ge13\). The signed squared-score charges are
bounded by \(2(3/4)^6\). The pair charges are bounded by
\((8/3)(3/4)^6\), using the squared norm \(2/3\) of the
difference between any two balanced indicator functions.
Both charge bounds are below one. The verifier checks each
integer dual multiplier in its exact cone and adds the
directed absolute coefficient error times the corresponding
variable bound. An upper bound below zero excludes the box.

The four upper bounds are below
\(-8.50\times10^{-8}\), \(-1.83\times10^{-7}\),
\(-9.54\times10^{-8}\), and \(-4.07\times10^{-8}\),
respectively. For three of these boxes, the numerical
control with the signed rows omitted returned a feasible
point. The four signed exclusions apply at \(3/4\).

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_signed_transfer.py \
      --verify --workers 8

Replay reconstructs the four rational boxes from the fixed
root and the recorded paths, recomputes all moment
enclosures, and does not invoke a conic solver.
[Signed cone checker](check_three_cell_signed_contact_signed_transfer.py) ·
[Four-witness receipt](three_cell_signed_contact_signed_transfer_verification.json.xz)

## Signed spatial certificates over a correlation interval

Two directed replays use the same frozen kernel at \(q=3/4\)
and the same 48 local regression tables. The contact correlation
\(r\) varies independently.

The four point witnesses above use no winner rows. Their two
frozen contact energy equalities, one absolute and one signed,
have the same residual \(S_q(A)-S_q(T)\) for any balanced
ordinary \(A\), by signed Parseval. Their sum of dual multipliers
can therefore enter the directed Taylor charge already used
for the absolute contact, together with the frozen slope and
first-weight floor multipliers. This replays all four old boxes
throughout \([749999/10^6,750001/10^6]\), with worst upper
margin below \(-8.14\cdot10^{-9}\).

For a fresh cone, write \(a_m=W_m(A)\) and
\(B_q=\sum_{m\ge1}q^m a_m\). The frozen signed equality
becomes the exact identity
\[
  \sum_{m\ge1}q^m W_m(1_A-1_T)
     =B_q+S_q(T)+\tfrac13-2\sum_i\langle 1_{A_i},T_q1_{T_i}\rangle.
\]
Use the original twelve explicit degrees in the spatial block.
A common 48-degree absolute spectrum and nonnegative tail mass
now link the frozen \(q,q^2\) aggregates and the frozen \(q\)
slope to the actual right-contact constraints at \(r\).
The three residual frozen aggregates each lie between zero
and their tail mass times the largest corresponding coefficient
beyond degree 48. Monotonicity there follows from \(q=3/4\).
The only variable-rate rows are the lower and upper contact
energy bounds, the slope constraint, and the first-weight floor.
For each ray the interval correction bounds the derivative of
the **combined** four rows on the actual moment box. The fixed
local regression, including its signed degreewise couplings,
is replayed unchanged. This generalizes the
[variable-rate absolute cone](#fresh-spatial-cones-with-a-variable-contact-correlation).

The retained receipt first reconstructs and replays the
whole original-root \([749/1000,751/1000]\) tree. On the nested
band \([749999/10^6,750001/10^6]\) it excludes three entire
unresolved parent leaves using the fresh signed cones.
Their depths are 16, 18 and 18, and their combined ambient
fraction is \(3/131072\). All three intersect the representative
wedge. The directed upper margins are below
\(-2.14\cdot10^{-8}\), \(-7.73\cdot10^{-8}\), and
\(-1.16\cdot10^{-8}\), respectively. This leaves 19,224
unresolved leaves, including 2,333 wedge representatives.

A matched unsigned numerical model returned nearly feasible
conic points on two of these three leaves at the band center.
The third also had an unsigned directed exclusion on this nested
band. A fourth selected parent leaf retained feasible numerical
points in the signed relaxation at the center and both endpoints
of the larger band. At the center its residual was about
\(6.15\cdot10^{-12}\), with first and second weights \(0.272790\)
and \(0.206143\), panel impurity \(0.346319\), and signed
mismatch \(0.313340\). These occupancy checks concern the conic
relaxation. The interval charge absorbs all three directed
margins over the wider \([0.749,0.751]\) band.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_signed_transfer.py \
      --verify research/plurality-stability/three_cell_signed_contact_signed_transfer_band_verification.json.xz \
      --workers 8
    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_signed_transfer.py \
      --verify --band 749999/1000000 750001/1000000 --workers 8

[Signed band receipt](three_cell_signed_contact_signed_transfer_band_verification.json.xz)

### Correlation subdivision with interpolated conic rays

A directed interpolation test reduces the interval charge.
Let \(\mathscr F(r,x)\) be the conic row vector of the fresh
model at \(r\) on fixed candidate coordinates \(x\).
On one segment \([l,u]\), normalize the two valid endpoint
rays \(y_l,y_u\) by their positive slope multipliers.
For \(r=(1-t)l+tu\) set \(y=(1-t)y_l+ty_u\).
The interpolated ray lies in the same dual cone.
The difference from the convex combination of the endpoint
pairings is
\[
  y\cdot[\mathscr F(r,x)-(1-t)\mathscr F(l,x)-t\mathscr F(u,x)]
   +t(1-t)(y_l-y_u)\cdot[\mathscr F(u,x)-\mathscr F(l,x)] .
\]
Only the four target-rate rows contribute.
With \(\Delta=u-l\), the absolute error is bounded by
\(\Delta^2/8\) times the larger endpoint-direction curvature
bound, plus \(\Delta/4\) times the derivative bound for the
difference direction. The code differentiates the explicit
simplex values and Hermite factors through these two orders.
The absolute spectrum has mass \(2/3\), and the first two
weights use the exact same joint coordinate support throughout
the segment. Each affine endpoint bound holds for every
candidate \(x\) in the box regardless of its contact rate.
At an actual contact the interpolated pairing is nonnegative,
so a strictly negative upper bound excludes the segment.

The replay checks contiguous chains of rational endpoint rays
on three original-root leaves. Their scopes and weakest
directed normalized upper margins are as follows.

| Leaf depth | Correlation interval excluded | Upper margin below |
| --- | --- | --- |
| 18 | \([0.749,0.751]\) | \(-3.33\cdot10^{-7}\) |
| 18 | \([0.7491,0.751]\) | \(-4.02\cdot10^{-8}\) |
| 16 | \([0.749,0.7509]\) | \(-4.15\cdot10^{-7}\) |

The full original band uniformly loses one leaf, leaving 19,226
unresolved and 2,335 wedge representatives.
On the common interval \([0.7491,0.7509]\) it loses all three,
leaving 19,224 unresolved and 2,333 wedge representatives.
The full-band chain uses four endpoints \(0.749,0.7492,0.7502,0.751\).
The two endpoint pilots outside the second and third certified
intervals were solver-unresolved. This is a uniform improvement
in the original-root frontier, with the remaining leaves still open.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_signed_transfer.py \
      --verify research/plurality-stability/three_cell_signed_contact_signed_transfer_interpolation_verification.json.xz \
      --workers 8

[Exact endpoint-ray chains](three_cell_signed_contact_signed_transfer_interpolation_verification.json.xz)

The same panel grid can transport an actual-correlation winner
inequality at a frozen kernel. For each label pair \(j,k\), let
\(b_{Ci}=\int_{C\cap A_i}(T_r-T_q)(1_{A_j}-1_{A_k})\,d\gamma\)
and \(m_{Ci}=\gamma(C\cap A_i)\).
These are the corrections to the corresponding frozen score
differences. Because the assigned panels are disjoint, applying
Cauchy–Schwarz on each gives the joint budget
\[
  \sum_{C,i:m_{Ci}>0}\frac{b_{Ci}^2}{m_{Ci}}
    \le \sum_{m\ge1}(r^m-q^m)^2 W_m(1_{A_j}-1_{A_k})
    \le \frac23\sup_{m\ge1}(r^m-q^m)^2 .
\]
An empty assigned panel has zero correction. The first
inequality allows the budget to retain the same label-pair
spectrum as the frozen cone. This is a necessary constraint for
a model with winner rows. The receipts above omit those rows.

## Actual-rate winner pilot with a shared residual correction

For each label pair retain the spectrum
\(v_{jk,m}=W_m(1_{A_j}-1_{A_k})\).
Its sum is \(2/3\), and \(\sum_{j<k}v_{jk,m}=3W_m(A)\),
since the nonconstant projected label vectors sum to zero.
Their three squared distances obey the usual two-vector
Gram inequality degree by degree. On the first two degrees,
they use the same head coordinates as the assignment cone.

For the residual above degree two, write
\[
      T_r=(r/q)^3T_q+(r-q)K_r,\qquad
      (K_r)_3=0,\qquad
      (K_r)_m=r^3\sum_{\ell=0}^{m-4}
                      r^{m-4-\ell}q^\ell\quad(m\ge4).
\]
This polynomial works across \(r=q\) without interval division.
Use one correction vector in each assigned slice, retaining
centeredness and symmetric global overlap. For either positive
multiplier \(T_q\) or \(K_r\), the slicewise Bessel budget on a
label pair is the corresponding weighted sum of \(v_{jk,m}\)
with the multiplier squared. A tail with maximum multiplier
\(K\) charges at most \(K\) times the tail overlap, since
\(a^2\le Ka\) on \(0\le a\le K\). This couples the new correction
budget to the same retained pair spectra and the frozen
residual. The five head modes use the actual rate \(r\).
Integrated price and winner envelopes use these common slices.
The price bounds from (PE2) remain inside \([-0.06,1/12]\)
on the tested band. Use the simplex value at the lower endpoint
for both bounds, and the arccosine at the upper endpoint for
the lower bound. Directed evaluation gives lower bound greater
than \(-0.05843\) and upper bound below \(0.08150\).

The matched numerical pilot tested the principal surviving leaf
and a near-simplex head control at \(0.749,0.750,0.751\).
The principal leaf remained solver-feasible in all three
actual-rate winner cones, with primal residual at most
\(3.40\cdot10^{-10}\). A ten-leaf sample at \(0.75\) included
the principal leaf and one seed-611 draw at each of nine
depths. Three leaves were already solver-infeasible in the
base relaxation. All seven others remained solver-feasible
with pair spectra and integrated winners.

The principal winner incumbents overstate the represented
second Hermite weight by \(0.1743\) to \(0.1764\) under the
box secants. Pinning the nine head coordinates near each pair
incumbent with radius \(10^{-6}\) removed five of the seven
incumbents in both controls, with and without winner rows.
Two remained solver-feasible, including one when panel masses
were also pinned within \(10^{-7}\).
A necessary head condition explains these five deletions.
At a right contact, the equality of stability and the slope
inequality give
\[
       2r W_1(A)+r^2 W_2(A)
           \ \ge\ 3(S_r(T)-1/3)-rS_r'(T),
\]
by subtracting three times the stability contribution from
each degree in the slope sum. The omitted coefficients in
\(3(S_r(A)-1/3)-rS_r'(A)\) are nonpositive above degree two.
Evaluating this cut on the actual squares of the represented
heads rejects exactly those five numerical incumbents.
Using the unrefined box maximum for the head and the endpoint
bound for the right side, the cut removes zero leaves on
\([0.749,0.751]\). It identifies a constraint lost to the
secants in the numerical incumbents.

The solver uses midpoint data. These tests quantify slack in
the relaxation and do not change the directed frontier.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/three_cell_signed_contact_winner_transport.py \
      --workers 8 --output /tmp/three_cell_winner_transport_experiment.json

The replay uses Clarabel 0.11.1 and the existing signed-grid inputs.
[Winner pilot](three_cell_signed_contact_winner_transport.py) ·
[Retained matched numerical outcomes](three_cell_signed_contact_winner_transport_experiment.json)

## Directed refinement using the actual quadratic head

Put \(C(r)=3(S_r(T)-1/3)-rS'_r(T)\). The right-contact
slope and value inequality above is equivalent to
\(2W_1+rW_2\ge C(r)/r\).
The checker encloses \(rC'(r)-C(r)\) strictly below zero
throughout \([749/1000,751/1000]\), using the existing
directed simplex value and derivative formulas.
Since \(W_2\ge0\), every contact in that band satisfies
\[
  2uW_1+u^2W_2\ge C(u),\qquad u=751/1000 .
\]
This test uses the first two weights of the actual head.
After centroid and projected-moment contraction, the
upper bound on each quadratic pair is obtained by
maximizing \(2(u_j^2+u_jv_j+v_j^2)\) at the vertices of
the rectangle intersected with the projected interval
for \(u_j+v_j\). The cut needs a strict upper-versus-lower
separation. Signed spatial witnesses can also be reused
where the enclosing subbox verifies the same witness.

The remainder of \(W_2\) beyond its tangent at the box
center is maximized when each pair of deviations reaches
its coordinate half-widths with the same sign. The maximum is
\(2\sum_j(d_{u,j}^2+d_{u,j}d_{v,j}+d_{v,j}^2)\).
Bisecting \(u_j\) reduces it by
\(3d_{u,j}^2/2+d_{u,j}d_{v,j}\), and likewise for \(v_j\).
The first weight has remainder
\(3(d_a^2+2d_b^2+d_d^2)/2\).
Weight the reductions by \(2u\) and \(u^2\) and split on
the largest reduction. Interval propagation contracts
each midpoint child only by necessary moment constraints.
A node is closed only when its directed cut passes or
both children close.

For the ten selected parent boxes from the actual-rate
winner pilot, at depth at most nine this split rule
excludes \(559985/654848\) of their exact dyadic ambient
volume. The relative-width control excludes
\(558207/654848\). Both leave an unresolved part of each
of these ten parents.

A separate depth-three sweep starting from the 2,336
surviving representatives of the original full-root
band archive closes 87 entire representatives on
\([749/1000,751/1000]\). Seventeen close without a split.
The proof trees for the 87 have 235 slope–value and
35 contraction terminal cuts. These parents have
disjoint path lineages from the three previous
signed-transfer interpolation exclusions. Including
the one signed-transfer exclusion valid throughout
the wider band leaves 2,248 representatives there.
Including all three on the common narrower band
\([7491/10000,7509/10000]\) leaves 2,246.

Replay both proof receipts from the repository root.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_exact_head.py --verify
    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_exact_head.py \
      --verify research/plurality-stability/three_cell_signed_contact_exact_head_frontier_delta.json

[Directed exact-head checker](check_three_cell_signed_contact_exact_head.py) ·
[Ten-parent comparison](three_cell_signed_contact_exact_head_verification.json) ·
[Complete subtrees for the 87 exclusions](three_cell_signed_contact_exact_head_frontier_delta.json)

## Shared lifted quadratic head pilot

For the common nine head coordinates \(x\), all absolute,
transfer and pairwise degree-one and degree-two energies
are affine in \(x\) and \(X=xx^{\mathsf T}\).
The shared relaxation uses the block constraint
\[
   \begin{pmatrix}1&x^{\mathsf T}\\x&X\end{pmatrix}\succeq 0
\]
and linearized products of valid box and geometric
support inequalities. It uses the same lifted head for
the ten spectral weights entering the signed cone.
The strongest tested model also retains local covariance
Gram constraints for each label and its complement.

The exact convex hull of lifted heads over a box can
still allow head weights above the squares of the
represented mean coordinates. For a single quadratic
pair with intervals \([\ell_u,h_u]\) and \([\ell_v,h_v]\),
choose endpoint Bernoulli variables \(U,V\) with means
\(u,v\) using a common uniform threshold. Their square
expectations attain the diagonal secants. Their mixed
expectation attains
\[
 \min\bigl(\ell_u v+h_v u-\ell_u h_v,\,
 h_u v+\ell_v u-h_u\ell_v\bigr).
\]
Choose different pairs and centroid coordinates
independently. The first- and second-degree absolute
weight envelopes can be attained simultaneously this way.
Thus a tighter geometric enclosure or restrictions on
the representing head distribution can still matter
when using a joint lift.

In the matched numerical pilot the principal original
box at \(r=0.75\) stays solver-feasible in all six variants.
Its excess second weight falls from \(0.17491\) in the
geometry SOCP to \(0.17223\) in the strongest lifted
model. Two other original boxes and the near-simplex
control also stay solver-feasible. The principal box
stays feasible at both endpoints of the band.

On the complete matched depth-four subdivision of the
principal box, both variants first reject the same four
empty supported-head subboxes. The geometry SOCP
reports seven numerically infeasible, four feasible and
one insufficient-progress result on the other twelve.
The strongest joint lift reports eleven numerically
infeasible and one insufficient-progress result.
The comparison adds product and covariance rows as well
as the shared semidefinite block. These solver outcomes
do not modify either directed frontier.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/three_cell_signed_contact_shared_head.py \
      --output /tmp/three_cell_signed_contact_shared_head.json

[Shared-head numerical model](three_cell_signed_contact_shared_head.py) ·
[Matched numerical receipt](three_cell_signed_contact_shared_head_experiment.json)

## Directed closure of the principal shared-head subtree

The principal parent is the original unresolved representative
with path \(\texttt{01112101102051317101102000}\).
The directed model first performs the exact projected contraction.
It adds the projected second-moment rows, their box-product
constraints, and the band-wide slope–value bound to the
shared-head cone with the absolute, transfer and pairwise
energies. The actual-rate contact value, slope and first-weight
rows are the only four rows that vary with the contact rate
(counting the two sides of the value row separately).
Pair spectra and Mehler transport are frozen at \(q=3/4\).
The directed cone omits actual-rate winner rows.

For a normalized box coordinate \(y_i=(x_i-c_i)/h_i\),
let \(X_{ij}\) represent \(y_i y_j\). The extra variables in
the ray formation have uniform bounds. The products \(X_{ij}\)
are in \([-1,1]\) on the true enclosure, each pair spectrum
sums to \(2/3\), and the conditional whitened head size is at most
\(\sqrt{m_C(p_C-m_C)}\le1/2\) on a panel of mass \(p_C\).
In the frozen pair correction the multiplier on degree \(m\ge4\)
is \((m-3)q^{m-1}\), bounded by \(729/1024\).
Each slice correction has magnitude at most one by
Cauchy–Schwarz, and each perspective charge is no larger
than the total pair energy, at most \(2/3\).
These bounds allow the existing directed residual correction
to be used with the enlarged cone.

An optional PSD directional row is available for any rational
\(v=(v_0,\ldots,v_9)\ne0\):
\[
 v_0^2+2v_0\sum_{i\ge1}v_i y_i
                   +\sum_{i,j\ge1}v_i v_j X_{ij}\ge0 .
\]
For an actual head this is the square of \(v_0+\sum_i v_i y_i\).
A numerical negative eigenvector can propose a direction.
The row is evaluated from its exact rational entries and its
validity is independent of the numerical eigenvalue.
When reusing a direction on a different box, substitute the
new affine coordinates into this same linear form before
squaring. This is the rank-one separation step of the PSD
outer-approximation method, here applied to a directed SOCP
with spatial and Hermite constraints.
[Bertsimas–Cory-Wright, Sections 2–3](https://arxiv.org/abs/1910.03143)

For some leaves the direct band bound is weaker than a
chain of endpoint rays. Each integer ray is certified at
its indicated endpoint, then rescaled by a positive
normalizer (its slope multiplier, the sum of its target-row
multipliers or the fixed ray unit). The existing paired
first-derivative and curvature bound applies to each
consecutive pair. The two endpoint row sums are separately
valid for any genuine contact at an intermediate rate.
Only their four fixed-form target rows require interpolation,
even when the two endpoints use different frozen cone rows.
Ordered endpoint rates cover the entire claimed band.

The matched depth-four tree has sixteen terminal boxes.
Eight close by exact contraction and one by the actual-head
slope–value test. Two close by direct shared-head SOCP rays,
and five by endpoint chains of lengths \(5,3,3,3,2\).
The largest directed upper bound among the conic tests is
less than \(-1.61\cdot10^{-7}\) in the selected normalizations.
All seven conic closures use the plain shared-head cone and
require zero PSD directions. Every moment point in the
principal parent is covered by the verified branch tree.
This closes the parent throughout \([0.749,0.751]\).

Its original path is disjoint from the 87 previous exact-head
closures and the earlier signed interpolation paths.
After overlaying the new receipt, the number of unresolved
representatives is 2,247 on the wide band and 2,245 on
\([0.7491,0.7509]\). Both band frontiers remain open.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_directional_subtree.py \
      --verify --workers 6

[Directed branch checker](check_three_cell_signed_contact_directional_subtree.py) ·
[Exact shared-head cone rows](check_three_cell_signed_contact_directional_head.py) ·
[Sixteen-leaf proof and endpoint rays](three_cell_signed_contact_directional_subtree_verification.json.xz)

## Directed rational PSD cuts at a coarse head

The positive-direction check uses the coarse principal child
ending in \(\texttt{40608130}\) at \(\rho=3/4\). The plain
coarse cone reached insufficient progress. Ten exact rational
directions proposed from a numerical semidefinite dual give a
directed SOCP upper bound below \(-3.21\cdot10^{-8}\), with
positive multipliers on all ten directional rows. This child
lies inside the principal full-band proof above, so this
point certificate adds no frontier exclusion.

In the matched numerical pilot, five of sixteen tested boxes
reported infeasibility and eleven remained solver-feasible.
Reusing eight exactly transformed bank directions on those
eleven boxes retained numerical feasibility in all eleven.
All eight tightened depth-three children of the second tested
representative retain feasible numerical points with positive
minimum normalized head eigenvalue. Their minimum across
the eight exceeds \(3.0\cdot10^{-4}\). These outcomes
measure the limited transfer of the tested directional bank.
They do not resolve any additional band box.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/three_cell_signed_contact_directional_head_pilot.py \
      --verify --workers 8

[Point-ray verifier and numerical pilot](three_cell_signed_contact_directional_head_pilot.py) ·
[Directed point witness and matched pilot receipt](three_cell_signed_contact_directional_head_experiment.json.xz)


## Finite balanced swaps in the actual-rate signed model

Let \(f_i=1_{A_i}\) be a balanced ordinary maximizer, fix distinct
labels \(i,j\), and choose slices \(B=C\cap A_i\), \(E=D\cap A_j\).
Write \(a=\gamma(B)\), \(b=\gamma(E)\), \(g=b1_B-a1_E\),
and \(U=T_r(f_i-f_j)\). If either slice is empty, the inequalities
below are void. For \(a,b>0\) the fractional assignment
\[
             f_\lambda=f+\lambda g(\mathbf e_j-\mathbf e_i)
\]
has the same masses and takes values in the simplex for
\(0\le\lambda\le1/\max(a,b)\).
The ordinary optimum also equals the fractional optimum.
Indeed \(T_r\) is compact on Gaussian \(L^2\) in the active finite
dimension, so the balanced fractional class has a maximizer.
If that maximizer has two labels positive on a set of positive
measure, an equal-mass split on a region where both labels
are bounded below gives two opposite nonzero feasible variations.
Strict positivity of \(T_r\) makes the quadratic objective
strictly convex along that line. Therefore the fractional
maximum is ordinary.

Use signed slice scores \(S_B=\int_B U\) and \(S_E=-\int_EU\)
and put \(L=bS_B+aS_E\).
Expanding the stability gain gives
\[
          S_r(f_\lambda)-S_r(f)
          =-2\lambda L+2\lambda^2\langle g,T_rg\rangle .
\]
It follows from optimality at the largest allowed \(\lambda\) that
\(\langle g,T_rg\rangle\le\max(a,b)L\).
The usual first-order swap condition is \(L\ge0\). Stationary
price differences cancel from \(L\).

Let \(h_B,h_E\) denote the vectors of first and second normalized
Hermite moments, and \(d_B,d_E\) their deviations from the
conditional panel means \(\overline H_C,\overline H_D\).
With \(W=\operatorname{diag}(r,r,r^2,r^2,r^2)\), set
\[
 A=(ab)(\overline H_C-\overline H_D)+b d_B-a d_E .
\]
The two cones
\[
 \|\sqrt W A\|_2^2\le (a+b)L,\qquad
 \|\sqrt W A\|_2^2\le\max(\gamma(C),\gamma(D))L
\]
are both necessary. If a mass enclosure implies \(a\ge b\),
one can replace \(a+b\) by \(a\), and likewise for the other
order. A common \(ab\) variable is used for all five moment
coordinates.

The integrated score \(S_B\) is \((W(h_i-h_j))\cdot h_B\)
plus \(z_{Ci,i}-z_{Ci,j}\), using the actual-correlation
transported residual. Analogously \(S_E\) uses the opposite
contrast on slice \(E\). Their magnitudes are at most \(a,b\).
Every product in the lower Hermite test and the integrated
scores has four McCormick rows after enclosing its two factors.
For a conditioned panel mass \(p\), one has
\[
    |d_{B,k}|\le\sqrt{\operatorname{Var}_C(H_k)}\sqrt{a(p-a)}.
\]
The uncentered moment is in
\[
    \frac p2\left[
         \overline H_{C,k}-\sqrt{\overline H_{C,k}^2+
                                     \operatorname{Var}_C(H_k)},\
         \overline H_{C,k}+\sqrt{\overline H_{C,k}^2+
                                     \operatorname{Var}_C(H_k)}\right].
\]
The latter bound follows by maximizing a linear functional
on the semicircle parameterized by \(a/p\) and
\(\sqrt{a(p-a)}/p\). These are explicit outward product bounds
for a directed implementation.

### Residual projections

One can retain a higher-degree component of the swap energy
without introducing new kernel integrals. Take
\(\chi=(I-\Pi_{\le2})(f_i-f_j)\). When
\(D_{ij}=\langle\chi,T_r\chi\rangle>0\),
\[
 \langle g,T_rg\rangle
   \ge \|\sqrt W A\|_2^2+
       \frac{\langle g,T_r\chi\rangle^2}{D_{ij}}.
\]
This follows from orthogonal Hermite degrees and
Cauchy–Schwarz in the \(T_r\)-inner product. The quotient is
zero when \(\chi=0\). The numerator's linear contrast before
squaring is \(b(z_{Ci,i}-z_{Ci,j})+
a(z_{Dj,j}-z_{Dj,i})\), and the denominator is the summed
transported residual overlap of the two labels. Any directed
positive upper bound for the denominator gives an extra
scaled coordinate in the same cones. For additional frozen
panel directions \(T_q Q_K\), where \(Q_K=(I-\Pi_{\le2})1_K\),
the identity
\[
  |\langle g,T_qQ_K\rangle|^2
       \le \langle (I-\Pi_{\le2})g,T_r(I-\Pi_{\le2})g\rangle
           \langle Q_K,T_{q^2/r}Q_K\rangle
\]
holds when \(q^2/r<1\). It follows degree by degree with
the Gaussian semigroup multipliers. Several such directions
can share their Gram matrix. These residual projections
give additional necessary constraints beyond the numerical
Hermite-head pilot.

### Matched floating-point pilot

At \(r=3/4\) the pilot uses the three original survivor boxes
and the near-exact simplex-head control in both the geometry
SOCP and the shared lifted model. It also examines the
sixteen depth-four children of the principal survivor after
projected coordinate contraction. The latter test has eight
empty contractions, five solver-infeasible baseline cones,
and three solver-feasible baseline cones.
A geometry SOCP on the principal box at each band endpoint
completes the 26 baseline cases.

The slice diagnostic ranges over all panel pairs and distinct
label pairs with both assigned masses at least \(10^{-4}\).
For each feasible incumbent it compares the low Hermite energy
to the exact product evaluation of the corresponding represented
score gap. The strongest violations come from a negative
score gap, so matched recuts select only pairs with positive
gap, at least \(10^{-10}\), and a finite violation exceeding
\(10^{-8}\). The largest finite violations in representative
cases are:

| Baseline case | Score gap \(L\) | Hermite gain with \(\lambda=1/\max(a,b)\) | Hermite gain with fixed panel scale |
| --- | ---: | ---: | ---: |
| Principal geometry SOCP | \(4.6244\cdot10^{-6}\) | \(3.4570\cdot10^{-5}\) | \(1.1587\cdot10^{-5}\) |
| Principal shared lift | \(4.0742\cdot10^{-7}\) | \(2.3907\cdot10^{-5}\) | \(5.2697\cdot10^{-6}\) |
| Contracted child ending in 40608030 | \(1.0835\cdot10^{-5}\) | \(3.5949\cdot10^{-5}\) | \(1.6784\cdot10^{-5}\) |
| Contracted child ending in 40608130 | \(1.1929\cdot10^{-5}\) | \(3.9595\cdot10^{-5}\) | \(1.8616\cdot10^{-5}\) |

Twelve of the thirteen feasible incumbents have at least one
selected violation. Adding the corresponding McCormick swap
rows to the full spatial box leaves all twelve broad tests
solver-feasible. With the original variables pinned within
\(10^{-7}\) of each incumbent, all twelve linear swap controls
remain solver-feasible, while the finite quadratic rows yield
five solver-infeasible, five insufficient-progress and two
numerical-error results. The five solver-infeasible cases
include the principal shared-lift incumbent and all three
contracted feasible incumbents. One near-simplex-head diagnostic
is also flagged. A simplex head does not specify the spatial
assignment and residual variables of the genuine simplex.
The pinning test only covers neighborhoods of numerical
incumbents. Full-box product slack still permits broad
feasibility.

The retained experiment uses Clarabel 0.11.1 on midpoint data.
These outcomes have no directed exclusion force. Replay by
running from the repository root.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/three_cell_signed_contact_finite_swaps.py \
      --workers 8 --output /tmp/three_cell_finite_swaps_experiment.json

[Finite-swap model](three_cell_signed_contact_finite_swaps.py) ·
[Matched numerical receipt](three_cell_signed_contact_finite_swaps_experiment.json)

## Adaptive batch of complete shared-head subtrees

The batch proof starts from the original moment representatives
on \([749/1000,751/1000]\). It replays the original root and excludes
path lineages already covered by the exact-head refinements, signed
interpolation overlays, and principal shared-head proof. The two
signed overlays valid on a narrower common band are also skipped
during this search, so each retained new parent is disjoint from
all previous overlays.

At each candidate, try exact projected contraction and the actual
slope–value test. Rank the partially open parents by the number of
remaining leaves, then by the largest
\(2u\overline W_1+u^2\overline W_2-C(u)\) across their leaves,
where \(u=751/1000\) and the upper bounds come from the contracted
head and projected dependent-label constraints. These rankings
choose proof work. A closure requires directed replay. Apply the
same shared lifted cone as for the principal parent to all remaining
terminal boxes, and use direct interval rays or endpoint
interpolation if required.

The depth-five sweep closed 44 eligible parents by exact
contraction and spectral geometry. All 24 selected partially open
parents closed with one direct shared-head SOCP ray each. A matched
deeper search using only exact cuts closed 68 parents at depth
seven, including 13 of the conically closed parents. The first
union therefore adds 79 complete parent exclusions. It retains 68
purely exact trees and 11 trees using the shared-head cone. The
first conic batch uses no PSD directional cuts.

A second batch excluded the first union from consideration
and ranked the remaining representatives after depth-seven exact
subdivision. All 96 selected parents close. Their 147 conic
terminal boxes require 145 direct rays and two endpoint chains.
Combining the two batches therefore closes 175 entirely new
representatives. The archived proof uses 156 direct rays,
two chains, and 1,873 exact leaves (1,328 slope–value, 526
contraction, 17 projected and two quadratic). The largest
retained conic upper bound is below \(-3.62\cdot10^{-7}\).
All ray proofs use the plain shared-head cone. The full-band
frontier decreases from 2,247 to 2,072 representatives,
or from 2,245 to 2,070 on the common narrower signed band.
This is a finite overlay for the stated interval.


Replay from the repository root.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_directional_batch.py \
      --verify --workers 6

[Directed batch checker](check_three_cell_signed_contact_directional_batch.py) ·
[Complete subtree receipt](three_cell_signed_contact_directional_batch_verification.json.xz)

## Directed shared-head subtrees on higher bands

The original-root cover can be replayed on the whole interval
\([79/100,91/100]\). The split tree is the same one as in the two
narrow higher-band archives, and every leaf is rechecked at the broad
interval. The 77,960 uniform exclusions leave 20,253 unresolved
boxes and 2,516 representatives. The broad proof uses no conditional
upper anchors.

The shared-head subtrees keep the spatial kernel, its signed
comparison and the pair-spectrum correction at \(q=3/4\). The
balanced Gaussian coordinate caps come from arbitrary fixed quota
prices and hold independently of the contact rate. The frozen contact
equality, slope and first-weight floor are erased. The four exact
target rows then carry all contact-rate dependence. For the cheap
slope–value test and the additional fixed cone row, the first two
weights satisfy \(2uW_1+u^2W_2\ge C_{\mathrm{band}}\), with \(u\)
the band upper endpoint and \(C_{\mathrm{band}}\) obtained by the
same directed test as the three-quarter-rate proof. Both the exact
projected contraction and the lifted product rows are unchanged.

On the continuous broad interval nine complete representative
subtrees close by projection and quadratic geometry at depth at
most five. On \([849/1000,851/1000]\), 12 additional promising
parents are split to depth two for shared-head tests. Eight close
completely, with 23 direct cone leaves and nine endpoint chains.
The largest upper bound among these full-cone proof trees is below
\(-1.95\times10^{-7}\). On \([1799/2000,1801/2000]\), the analogous
12-parent pilot closes four complete subtrees with 15 direct cone
leaves and one exact spectral-support cut. Its largest upper bound
is below \(-2.44\times10^{-6}\). No conic closures in these two narrow experiments
use PSD directions or actual-rate winner rows.

### Broad-band conic parents and the high-end relaxation

Five further original representatives close throughout
\([79/100,91/100]\), using the fixed spatial kernel and
the varying contact rows. Their twenty terminal subboxes
are covered by two direct shared-head conic rays and
eighteen endpoint ray chains. The largest directed
upper bound in these five proofs is less than
\(-1.22\cdot10^{-6}\) in the selected normalizations.
All of the witnesses use the plain shared-head cone.
The four old narrow-band paths
\(\texttt{00112001112030405031}\),
\(\texttt{00112001112030405131}\),
\(\texttt{00112001112030415031}\), and
\(\texttt{00112001112030415131}\) are now certified on
the entire broad interval. Path \(\texttt{00112001112031}\)
is a new closure in all profiles.

For the new path, the search checked 57 short original
representatives not covered by the previous overlays.
After depth-two head contraction it first tested whether
each open child had a directed ray at the right endpoint
\(r=91/100\), then attempted broad endpoint interpolation.
Among the other 56 parents, each has at least one child
that remained numerically feasible in the endpoint shared
cone (50 AlmostSolved, 6 Solved). Solver feasibility is
a diagnostic of the current relaxation and carries no
proof force about realizable partitions.

The retained broad profile now has 14 whole parent
exclusions. The two narrower profiles each add four
conic parents disjoint from the broad profile. Thus the
remaining counts are 2,502 on \([79/100,91/100]\) and
2,498 on each narrow band before the older disjoint
unsigned witness. Including that witness leaves 2,497
on each narrow band. The five-root extension neither
reuses nor modifies the original-root subdivisions.
The same higher-band verification command replays all
three updated profiles.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_band_frontier.py \
      --verify research/plurality-stability/three_cell_signed_contact_band_frontier_broad_verification.json.xz
    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_high_band_subtrees.py \
      --verify --workers 8

[Continuous broad band root](three_cell_signed_contact_band_frontier_broad_verification.json.xz) ·
[Higher-band subtree replay](check_three_cell_signed_contact_high_band_subtrees.py) ·
[Retained higher-band overlays](three_cell_signed_contact_high_band_subtrees_verification.json.xz)

Two more whole broad parents close with one four-ray directed chain each,
without splitting the head. These chains are valid on the entire
\([79/100,91/100]\) and use only the shared-head cone. The larger of the
two normalized upper bounds is below \(-0.0016\). The search checked
100 selected parents at the right endpoint, of which 18 replayed at
that endpoint. Only the two retained parents completed the whole-band
test. The broad spatial overlay now excludes sixteen original parents
and leaves 2,500 representatives by itself. With the earlier disjoint
unsigned witness, each narrower higher band has 2,495 remaining before
the centroid-coupled LP overlay below.

## Directed joint projected-head LP

On the correlation band the existing actual-head test requires
\(2uW_1+u^2W_2\ge C_{\mathrm{band}}\), with \(u\) the upper endpoint.
The former cheap test maximizes the three degree-two coefficient
pairs independently using their rectangular and label-sum bounds.
One can also retain the full projected second-moment constraints as
linear rows. These couple different degree-two coefficients within
each label, so that the separate pair maxima need not be jointly
possible.

For a coefficient pair \(x,y\), its exact contribution to \(W_2\) is
\(x^2+y^2+(x+y)^2\). Introduce one linear-program variable \(z\) for this
contribution. A square on \([l,h]\) lies below the secant
\((l+h)s-lh\). This gives one upper affine majorant on \(z\) using
the three secants for \(x,y,x+y\), where the third interval comes
from the dependent label after directed projected contraction.
Two further valid affine majorants follow by using
\(z=2(x^2+y^2+xy)\) and either box bound
\[
 xy\le u_xy+l_yx-u_xl_y,\qquad
 xy\le l_xy+u_yx-l_xu_y.
\]
The remaining linear rows are the directed projected second-moment
constraints, with the third label eliminated exactly. Irrational
coefficients are replaced by rational centers and their directed
radius errors are added to the right sides using the unit head cube.

For the resulting nine-variable auxiliary polytope \(Aw\le b\)
inside a box \([\ell,h]\), write \(c\cdot w=\sum_j z_j\).
Every nonnegative rational row multiplier \(\lambda\) proves
\[
 W_2\le
 \lambda^{\mathsf T}b+
       \sum_j
       \max\{(c-A^{\mathsf T}\lambda)_j\ell_j,\,
             (c-A^{\mathsf T}\lambda)_j h_j\}.
\]
HiGHS proposes multipliers in the search. The checker uses only
their dyadic integer numerators and this exact rational inequality
on each terminal, followed by the uniform slope test with the
directed \(W_1\) upper bound. Each subdivision can use the contracted
box because its discarded points violate necessary projected
bounds. A complete proof replays both children at every split.

Three targeted waves exclude 182 additional original representatives
over \([749/1000,751/1000]\), disjoint from all earlier overlays.
The first two waves used depth caps eight and nine, with 64 and
224 parents ranked by the independent pair upper slack.
The third tested 192 previously untried parents at depth nine,
ranking by the joint projected LP upper slack at each original box.
The proof has 1,063 LP terminals and 2,573 inherited terminals,
with no spatial cone rays. An ablation on those same 182 parents
closes 68 using the same deterministic contracted splits and
depth caps when the LP cut is disabled. The frontiers shrink to
1,890 on the wide band and 1,888 on the narrower common signed
band. The compressed certificate is 44,832 bytes.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python \
      research/plurality-stability/check_three_cell_signed_contact_projected_lp.py \
      --verify --workers 6

[Projected LP checker](check_three_cell_signed_contact_projected_lp.py) ·
[Directed complete-subtree receipt](three_cell_signed_contact_projected_lp_verification.json.xz)

### Coupled centroid and projected second moments

The projected upper bound can keep the three centroid coordinates in the same linear program as the six quadratic Hermite coordinates. Fix a direction and a label, and let \(m=\mathbb E[Zh(Z)]\) and \(v=\mathbb E[Z^2h(Z)]\), where \(0\le h\le1\) is the conditional label probability and \(Z\sim N(0,1)\). For \(a<b\),
\[
q(Z)h(Z)\ge\min(q(Z),0),\qquad q(z)=(z-a)(z-b).
\]
Thus \(v\ge (a+b)m + b_p(a,b)\), where \(p=\mathbb E h\) and \(b_p(a,b)=\mathbb E\min(q(Z),0)-abp\). Applying the same inequality to \(1-h\) and reflecting \(Z\) yields valid affine upper bounds for \(v\). The replay uses the existing directed support-intercept routine at \(p=1/3,2/3\), with a finite bank of slopes. For each of the 14 projection directions it retains affine rows in the actual \(m\) and \(v\). The choice of support slopes affects strength. Each chosen row remains valid throughout the subbox. Outward coefficient errors in the rows are charged against the retained box.

Add one shared variable \(w=W_1\) and the existing three variables \(z_j=x_j^2+y_j^2+(x_j+y_j)^2\) for the quadratic head, with \(W_2=\sum_j z_j\). The relaxation uses affine tangents and box upper bounds for the squares, the centroid secant, the centroid PSD and \(D_3\) rows, and \(w+\sum_jz_j\le2/3\). The same \(w,z_j\) also satisfy the certified unconditional spectral support rows. The objective \(2u w+u^2\sum_jz_j\), with \(u\) the upper endpoint of the correlation band, must reach the directed lower bound from the contact value and derivative. For any proposed rational nonnegative multiplier \(\lambda\), an exact upper bound over \(Ax\le b\) and \(l\le x\le h\) is
\[
  \lambda^{\mathsf T}b+\sum_j\max\{(c-A^{\mathsf T}\lambda)_j l_j,(c-A^{\mathsf T}\lambda)_j h_j\}.
\]
Numerical optimization proposes multipliers. Every accepted terminal strictly separates the directed necessary lower bound using this rational estimate.

The centroid-coupled receipt excludes 613 additional whole original-root
representatives throughout \([749/1000,751/1000]\), using 12,766 joint LP
terminals and 10,188 inherited directed terminals. On the first 160
selected parents, the previous projected LP closed 37 with the same
split policy and depth caps. Across the next five ranked batches,
the joint search closed 270 parents. Four further disjoint batches of
96 parents yielded 48, 52, 49 and 34 complete replays.
The completed trees leave 1,277 representatives on the wide band and
1,275 on the common narrower signed replay interval.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_centroid_lp.py --verify --workers 6

[Verifier](check_three_cell_signed_contact_centroid_lp.py) · [Receipt](three_cell_signed_contact_centroid_lp_verification.json.xz)

### Coupled centroid replay on the wider band

The same centroid-coupled rows close 21 independent original-root
parents throughout \([79/100,91/100]\), using 1,949 LP terminals and
205 inherited directed terminals. Eight more whole parents fail a
single projected-centroid row at the root. This gives 29 independent
closures in the broad centroid receipt. Exact replay starts from the
independent broad archive and checks parent boxes and disjointness
from the broad spatial overlay. Three centroid paths overlap with
the earlier narrow replay near \(0.85\). The combined counts are
2,471 open representatives on \([0.79,0.91]\), 2,469 on
\([0.849,0.851]\), and 2,466 on \([0.8995,0.9005]\).

The unsplit broad derivative bound loses most of the available margin. Put \(C(r)=3(S_r(T)-1/3)-rS'_r(T)\). Since \(W_2\ge0\), monotonic decrease of \(C(r)/r\) on a band \([l,u]\) would imply the single band inequality \(2uW_1+u^2W_2\ge C(u)\). In a directed diagnostic on 16 equal subintervals of \([79/100,91/100]\), the largest upper bound for \(rC'(r)-C(r)\) was below \(-0.415\). This raises the broad threshold from about \(0.1040\) to \(0.41359\). A further run at the stronger threshold closed none of the next 96 ranked parents through depth ten. Four independently tested rate subdivisions closed none of 32 other ranked parents through depth nine. The recorded 21-parent replay uses the unsplit threshold; these diagnostics give no additional frontier exclusions.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_high_centroid_lp.py --verify --workers 6

[Wider-band verifier](check_three_cell_signed_contact_high_centroid_lp.py) · [Wider-band receipt](three_cell_signed_contact_high_centroid_lp_verification.json.xz)

### Pure projected feasibility on the broad band

A numerical full absolute-spectrum test at \(r=0.91\) flagged eight of
48 selected open parents, and those same eight flags persisted at each
hundredth from 0.79 to 0.91. Five conditional upper-anchor rows at
0.92, 0.94, 0.96, 0.98 and 0.99 changed none of the outcomes, nor the
optimized first Hermite weight on the 40 numerically feasible boxes.
All eight flags admit a certificate using the same single projected
support inequality, with no spectral multiplier. For the first label
in the first coordinate direction, the row is
\[
 v\ge(87/32)m+b,
\]
where \(m\) and \(v\) are the first and raw second Gaussian moments,
and \(b\) is the directed support intercept for mass \(1/3\).
For each of the eight parents the outward box upper bounds on
\(v-(87/32)m-b\) after contraction are strictly negative.

The verifier uses the zero-objective instance of the rational
box-plus-LP bound above, with the spectral-bank constraints omitted
and unit multiplier on this projected row. The minimum separation
exceeds \(0.00014645\). All original broad survivors were screened
at whole-parent resolution, and this test produced exactly these
eight further closures. It relies on moment geometry alone.

### A monotone contact floor on the lower part of the broad band

Write \(C(r)=3(S_r(T)-1/3)-rS'_r(T)\) for the contact head floor.
The Hermite series of the balanced simplex gives
\[
  \left(\frac{C(r)}r\right)'
    = W_2(T)-\sum_{m\ge4}(m-1)(m-3)r^{m-2}W_m(T).
\]
The right side is nonincreasing because all \(W_m(T)\) are
nonnegative. The series can be differentiated on compact
subintervals of \((0,1)\) since \(\sum_m W_m(T)<\infty\).
At \(r=1/2\), the directed enclosure of \(rC'(r)-C(r)\)
lies in
\([-0.00264547357518,-0.00264547357516]\).
It follows that \(C(r)/r\) is strictly decreasing throughout
\([1/2,1)\). For a hypothetical right contact with \(l\le r\le u\),
\(l\ge1/2\), divide the quadratic head constraint by \(r\).
Since \(W_2(A)\ge0\), this gives the single usable band cut
\[
         2uW_1(A)+u^2W_2(A)\ge C(u).
\]
The verifier evaluates both the strict sign at \(1/2\) and
the endpoint floor by Arb, using the existing simplex value
and derivative evaluator.

On \([79/100,41/50]\), the resulting endpoint floor has lower bound
\(C(41/50)>0.53134231\). Using this floor and the existing
centroid-coupled constraints closes 179 further original-root
representatives from among the 2,471 open on the broad band.
The replay checks 1,171 joint and 575 inherited directed terminals,
with exact parent lineage, disjointness and both children retained
at each split. The root pass screened all 2,471, followed by
subdivision through depth nine on 180 ranked roots.
There are 2,292 open representatives on this subinterval with the
listed overlays. These exclusions apply on the subinterval only.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_lower_band_centroid_lp.py --verify --workers 6

[Lower-band verifier](check_three_cell_signed_contact_lower_band_centroid_lp.py)
· [Lower-band receipt](three_cell_signed_contact_lower_band_centroid_lp_verification.json.xz)


### Original-root cover between the lower certificate and the three-quarter band

The retained replay covers the full original moment domain on
\([1731/2500,749/1000]\). It uses the previously retained split
shape as a guide. Every terminal is tested with the constraints
for the new interval, including the monotone endpoint head floor.
The root replay excludes 48,155 centroid terminals, 25,460
quadratic terminals and 21,558 projected terminals. It leaves
17,831 open leaves, including 2,262 symmetry representatives.
The remaining ambient fraction at this stage is
\(6271425/268435456\).

An exact overlay excludes 919 disjoint whole representative
parents uniformly over the same interval. The overlay contains
9,459 joint LP terminals and 9,598 inherited directed terminals.
The search first closed 388 parents with direct bounds and 348
by retesting previously useful split shapes at the new interval.
Three new adaptive batches of 128 parents then yielded 73, 67
and 43 further whole closures. The final lower-gap frontier has
1,343 open representatives. Coverage of the original root and
all retained midpoint children is checked on replay.

A numerical diagnostic retained the shared-rate spectral
variables on 16 subintervals. Several joint support bounds
tightened, but the matched search among 1,386 previously feasible
representatives gave no additional direct LP exclusions. Those
experimental rows are not needed for the retained proof.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_lower_gap_frontier.py --verify --workers 6

[Lower-gap verifier](check_three_cell_signed_contact_lower_gap_frontier.py)
· [Full-root receipt and overlays](three_cell_signed_contact_lower_gap_frontier_verification.json.xz)


### Directed subinterval refinements of the lower-gap cover

The lower-gap full-root receipt leaves 1,343 original representatives.
For each subinterval below, recompute the monotone endpoint contact
floor and the spectral support rows. Then check each recorded overlay
on one full open parent from the pinned base receipt.

| Correlation band | Closed parents | Open parents | Joint LP terminals | Inherited terminals |
| --- | ---: | ---: | ---: | ---: |
| \([1731/2500,7/10]\) | 744 | 599 | 859 | 1,048 |
| \([1731/2500,71/100]\) | 621 | 722 | 840 | 874 |
| \([71/100,73/100]\) | 247 | 1,096 | 71 | 176 |

Counts are relative to the same 1,343-parent base. Each overlay has
its own correlation scope. The same search on \([73/100,749/1000]\)
tested all parents directly and 96 selected adaptive roots without a
complete new parent proof.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_lower_gap_refinement.py --verify --workers 4

[Subinterval verifier](check_three_cell_signed_contact_lower_gap_refinement.py)
· [Subinterval receipt](three_cell_signed_contact_lower_gap_refinement_verification.json.xz)


### Directed Schur-flux exclusions across the full lower gap

The Schur bound (IB7) also gives affine rows in the shared quadratic
head after fixing a centroid probe within each contracted box. Use an
orthonormal coordinate system for the label plane, let
\(D=\sum_i B_i^2\), and set \(Q=C^{-\mathsf T}D C^{-1}\), where
\(C\) is the invertible active centroid matrix. Then
\[
 J^{-1}\succ rI+r^2(1-r)Q.
\]
Write \(b=p_*^2/(uS'_u(T))\) for the upper endpoint \(u\) of the
tested band \([l,u]\). The flux lower bounds following (IB8) give
\(J\succeq 3bI/2\) and \(J\succeq b d_e d_e^{\mathsf T}\), where
\(d_e\) is an edge vector of norm \(\sqrt2\). Put
\(c=\min\{l^2(1-l),u^2(1-u)\}\). These imply
\[
 Q\preceq q_{\rm all}I,\qquad
 v_e^{\mathsf T}Q v_e\le q_{\rm edge},\qquad
 q_{\rm all}=\frac{2/(3b)-l}{c},\quad
 q_{\rm edge}=\frac{1/(2b)-l}{c},\quad v_e=d_e/\sqrt2 .
\]
For the rank-one bound, compare \(b d_e d_e^{\mathsf T}\) to
\((rI+r^2(1-r)Q)^{-1}\) and conjugate by its inverse square root.
Hermite positivity gives monotonicity of \(r S'_r(T)\), and
\(r^2(1-r)\) takes its minimum at a band endpoint.

Let \(C_0\) be the invertible centroid midpoint used by the verifier.
For a fixed matrix \(Z\), decompose
\(C C_0^{-1}Z=Z+(C-C_0)C_0^{-1}Z\).
If \(q_Z\) bounds \(\operatorname{tr}(Z^{\mathsf T}QZ)\), then
\[
 \left(\sum_i\| B_i C_0^{-1}Z\|_{\rm F}^2\right)^{1/2}
 \le \sqrt{q_Z}+\sqrt{q_{\rm all}}\,
        \max_{C\ {\rm in\ box}}\|(C-C_0)C_0^{-1}Z\|_{\rm F}.
\]
The verifier uses the three probes \(Z=v_e\), with \(q_Z=q_{\rm edge}\),
and \(Z=I/\sqrt2\), with \(q_Z=q_{\rm all}\). Convexity reduces the
last maximum to the eight rational centroid corners. After squaring,
the left side is affine in the shared lifted head. Every realized
head also satisfies the retained rational PSD direction inequalities.

The directed replay combines these rows with the existing projected
moment and contact conditions. It closes 65 entire original
representatives on \([1731/2500,749/1000]\), leaving 1,278. The
largest normalized dual upper bound is below \(-2.54569\cdot10^{-7}\).
Every dual correction uses the exact contracted bounds on the head
and weight variables and the unit bounds on realized normalized
lift products. The retained witnesses use no numerical eigenvalue
decision in replay.

Taking the union with the subinterval overlays gives 599 remaining
representatives through \(7/10\), 722 through \(71/100\), and 1,071
through \(73/100\), all starting from \(1731/2500\). The first two
subinterval overlays already contain the 65 Schur exclusions.
The \(73/100\) overlay contains 40 of them.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_schur_flux.py --verify --with-subintervals --workers 4

[Schur-flux verifier](check_three_cell_signed_contact_schur_flux.py)
· [Schur-flux receipt](three_cell_signed_contact_schur_flux_verification.json.xz)


### An affine joint flux-and-tail bound for a contracted box

Set $T=uS'_u(T_{\rm simplex})$, $a=a_{\max}(u)$ and
$\kappa=\max\{3p_*^2/(2T),p_*/a\}$. A direction-by-direction
Cauchy--Schwarz lower bound and the score gradient bound give
$J\succeq\kappa I_E$. On $[l,u]$ write
\[
 R=r C^{-\mathsf T}DC^{-1}+C^{-\mathsf T}M_{\rm tail}C^{-1},
 \qquad
 q=\frac{\kappa^{-1}-l}{\min_{r\in[l,u]}r(1-r)}.
\]
Then $R\succeq0$, $R\preceq qI_E$ by (IB7), and with
$U=(rI_E+r(1-r)R)^{-1}$ one has
\[
 J\prec U=r^{-1}I_E-(1-r)UR
 \preceq l^{-1}I_E-\kappa(1-u)R.
\]
Here $UR$ is symmetric since $U$ is a function of $R$, and
$U\succeq\kappa I_E$ implies $UR\succeq\kappa R$.

For a fixed invertible centroid midpoint $C_0$ define
$E=(C-C_0)C_0^{-1}$ and $H=C_0^{-\mathsf T}M_{\rm tail}C_0^{-1}$.
For every $\epsilon>0$, matrix Young's inequality applied to
$R^{1/2}(I_E+E)$ gives
\[
 R\succeq\frac{l C_0^{-\mathsf T}DC_0^{-1}+H}{1+\epsilon}
          -\frac q\epsilon E^{\mathsf T}E .
\]
Indeed $(I_E+E)^{\mathsf T}R(I_E+E)
 =C_0^{-\mathsf T}(rD+M_{\rm tail})C_0^{-1}$ and the exact
quadratic part $rD$ is at least $lD$. Also
$0\preceq H\preceq q(I_E+E)^{\mathsf T}(I_E+E)$.
These bounds and the upper secant for $U$ give affine 2-by-2
positive-semidefinite conditions in the shared lifted head,
the symmetric tail $H$, and the three reciprocal edge weights.

The derivative total $t=\sum_e t_e$ satisfies
\[
 \operatorname{tr}(C_0^\mathsf T H C_0)=t/r-W_1-2rW_2.
\]
Consequently the model retains both
$\operatorname{tr}(C_0^\mathsf T H C_0)\ge t/u-W_1-2uW_2$
and the lower bound obtained from the omitted stability,
\[
 \operatorname{tr}(C_0^\mathsf T H C_0)
 \ge \frac3u\big(S_l(T_{\rm simplex})-1/3-uW_1-u^2W_2\big).
\]
The right side of the latter may be negative, in which case it follows
from positivity. The upper trace bound is $T/l-W_1-2lW_2$.
The direct value and slope inequalities also give
$t\ge lW_1+2l^2W_2$ and
$t\ge3(S_l(T_{\rm simplex})-1/3)-2uW_1-u^2W_2$.
The important point is that the same edge $t_e$ enter the cone and
the trace of the same tail.

The certificate bounds edge variables by
$w_e\le 1/(2l)$ from (IB1), $t_e\le T$ from the right contact,
and $\ell_e\le\sqrt{T/(2l)}$ from Cauchy--Schwarz.
It bounds $H$ in operator norm by
$(T/l)\|C_0^{-1}\|_{\rm F}^2$ since $M_{\rm tail}\succeq0$.
Every normalized lifted product lies in $[-1,1]$.
All multipliers used in directed replay are integer orthant
or Lorentz cone elements, with the PSD direction cuts valid
on exact head products.

The matched depth-five search on 48 open first-band representatives
produced four complete directed trees. Three of these also closed
with the old Schur model at the same depth and are retained using
that probe-only model. Path
011120011121503141600110210010210110200010
uses seven joint-tail conic terminals and three centroid LP terminals.
The other retained trees use fourteen old conic terminals, fourteen
centroid LP terminals and one cheap quadratic terminal.
The largest normalized dual upper bound is below
$-4.41173\cdot10^{-8}$.

The unbranched comparison on all 599 first-band representatives left
every box successfully solved by each of the old Schur, shared-head
joint edge, and shared-head joint edge with the derivative-tail
matrix models. The older broader-LP incumbent screen was not
a matched test of the first-band spectral restrictions.
Using first-band centroid LP incumbents, 318 of 599 fail the exact
quadratic slope–value comparison. Among the remaining 281 nominal
points the capped edge cone flags four, and the uncapped cone
flags two of these four. Every one of the four violates both
the nonnegative contact stability tail and the ordinary slope budget
at both band endpoints. Hence these point flags do not survive
the independent spectral controls.


For a unit probe $v\perp d_e$, the gradient cap raises the sharp
scalar support to $(3/2)\max\{p_*^2/T,p_*/a\}$.
Only the other two edges contribute, with equal squared projections
$3/2$, and the minimum of their length sum is $p_*$. With their
slope allocations proportional to their lengths, the support value
is approached by letting the unused edge consume arbitrarily little
slope. In the first band the capped support exceeds $0.697$
while the uncapped support is below $0.475$.

The stronger directional order $J\succeq 6p_*vv^{\mathsf T}/(5a)$
also holds in this band. To verify it, the gradient cap gives
$J\succeq a^{-1}\sum\ell_e d_e d_e^{\mathsf T}$. It suffices to
verify the latter order at the six perimeter vertices because
the recession directions only increase this matrix. A zero-edge
vertex has eigenvalues $p_*$ and $3p_*$ before division by $a$.
If its vanishing edge is $e$, then $v$ is a $3p_*$-eigenvector.
If another edge vanishes, then the squared overlap with the
$3p_*$-eigenvector is $1/4$, so the inverse quadratic form at $v$
is $5/(6p_*)$. The two eigenvalues at a positive vertex are
$3p_*-P$ and $3(P-p_*)$. Both exceed $6p_*/5$ since
$7p_*/5<P<9p_*/5$. Combining this rank-one order with the Schur
upper bound gives
\[
 v^\mathsf TQv < \frac{5a/(6p_*)-l}
                     {\min_{r\in[l,u]} r^2(1-r)}.
\]
These complementary cuts did not flag any of the 599 unbranched
boxes. At the decisive parent, both the joint cone with the tail
removed and the old cone with only these extra complementary probes
left an open branch at depth five.


### First-gap subtree replay

Starting from the 599 representatives of the first band
\([1731/2500,7/10]\), the existing centroid-coupled bound
and adaptive subdivision close a further 148 complete
parents. A separate replay of the joint flux trees closes
four parents, one already in the 148. Their exact union leaves
448 representatives. Recomputing the spectral rows on
\([4329/6250,139/200]\) gives 172 whole-parent exclusions
after the same union, leaving 427 representatives on that
narrower band.

The matched depth-ten optimization of the split axis from
the worst LP margin of its two children closed 9 of 100
selected parents. The secant-error rule closed 13 on the
same sample, with seven in common. Both sets of valid trees
enter the union. Neither search proposes removing a parent
if any child remains unresolved.

The stand-alone anisotropic test (IB19), including the
saturated derivative-tail budget, was evaluated by
floating-point probe optimization on the first-band centroid
LP incumbents at \(r=0.70\). Of the 599 heads, 242 pass both
the nonnegative stability-tail and joint slope–value checks
using the actual squared head coordinates. No tested probe
of (IB19) excluded those 242 heads. The closest saturated
margin was approximately \(-0.0402\). These tests concern
the selected heads, while the verified joint-tail cone uses
a shared orientation across the candidate edge data.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_contact_first_gap.py --verify --with-joint --workers 4

[Whole-parent LP verifier](check_three_cell_signed_contact_first_gap.py)
· [Whole-parent LP receipt](three_cell_signed_contact_first_gap_verification.json.xz)
· [Joint flux verifier](check_three_cell_signed_contact_joint_flux.py)
· [Joint flux receipt](three_cell_signed_contact_joint_flux_verification.json.xz)
