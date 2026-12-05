# An anchored three-point cut for radial profiles

Let \(T\) be the regular three-cell simplex and let \(A\) be any
ordinary balanced planar partition. Put
\(N_A(\theta)=1-S_{\cos\theta}(A)\). Fix \(22/25<r=\cos\theta<1\)
and assume \(S_r(A)\ge S_r(T)\). Write
\[
 q=\left\lceil\frac{\arccos(22/25)}{\theta}\right\rceil,\qquad
 k=\lfloor q/2\rfloor,\qquad
 W_T=qN_T(\theta)-N_T(q\theta).
\]
One may also take any integer \(q\ge2\) with
\(q\theta<\pi/2\) and \(0<\cos(q\theta)\le22/25\).
Using \(X,Z\) independent standard planar Gaussians, set
\[
 X_1=X,\qquad X_0=rX-\sqrt{1-r^2}\,Z,\qquad
 X_2=rX+\sqrt{1-r^2}\,Z .
\]
Let \(L_j\) be the label of \(X_j\) in \(A\). The three-point cut
satisfies
\[
 k\big[\,2\Pr(L_0=L_2\ne L_1)+
                 \Pr(L_0,L_1,L_2\text{ all distinct})\,\big]\le W_T .
                                                               \tag{ACR1}
\]
Every nonsimplex \(A\) has strictly positive return probability in
(ACR1). This holds for all measurable cells, with no interface or
connectedness assumption.

Let \(p(t)\) denote the three circular widths at physical radius
\(t\). Define
\[
 \Psi(p,m,z)=
     \sum_i(m_i-p_i-z_i)_+
        +\sum_i(p_i+z_i-m_i-1)_+ .
\]
A consequence of (ACR1) for the radial widths alone is
\[
 k\,\mathbb E\Psi\big(p(|X_0|),p(|X_1|),p(|X_2|)\big)\le W_T .
                                                               \tag{ACR2}
\]
The integrand is the exact best lower bound when retaining the
three vectors of conditional label marginals. Thus violations of
(ACR2) exclude every angular realization of the radial profile.

## Rotation-chain comparison with a proved correlation

Take a Gaussian rotation \(Y(t)=U\cos t+V\sin t\) with independent
standard \(U,V\), and observe its labels at
\(t=0,\theta,\ldots,q\theta\). The sum of the \(q\) single-step
disagreements less the endpoint disagreement is nonnegative by
the triangle inequality for the discrete label metric.
For a two-step block it is two on a return to the initial label
after a different middle label, one on three distinct labels,
and zero otherwise. The total chain slack is at least the sum
of the slacks on any disjoint blocks. This follows by applying
the triangle inequality to the shortened chain joining the block
endpoints, retaining any unused one-step edges. The \(k\)
successive disjoint two-step blocks have the same law. On
recentering any block at its middle time its triple has the
displayed law for \(X_0,X_1,X_2\).

For the minimal \(q\), \(q\theta\in[\arccos(22/25),2\arccos(22/25))\),
so \(\cos(q\theta)\) is positive and at most \(22/25\).
The endpoint pair in either formulation is in the
[proved lower interval](THREE_CELL_COMPLETE_POLAR_BAND_080.md).
Consequently \(N_A(q\theta)\ge N_T(q\theta)\), while
\(N_A(\theta)\le N_T(\theta)\) by assumption. Taking expectations
gives (ACR1). The proof also gives
\[
 \sum_{\ell=1}^{b}
      \big[q_\ell N_A(\theta)-N_A(q_\ell\theta)\big]\le W_T
 \quad\text{if }q_\ell\ge1\text{ and }\sum_{\ell=1}^b q_\ell\le q.
                                                               \tag{ACR3}
\]
Individual longer blocks can thereby be used with the same anchor.
For \(q=2\), the budget is exactly the probability of three
distinct labels for the simplex, since a simplex cell is a
convex cone and the middle observation is the sum of the
endpoints divided by \(2r\). For example \(W_T<.014\) at \(r=.90\)
and \(W_T<.007\) at \(r=.95\), by the
[closed simplex formula (D0)](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex).

## Exact minimum with three label marginals

For label \(i\) the two bad indicator patterns are middle-only
and both-endpoints-only. The first has probability at least
\((m_i-p_i-z_i)_+\), since the middle occurrences covered by
either endpoint have probability at most \(p_i+z_i\).
The second has probability at least \((p_i+z_i-m_i-1)_+\),
since the event that at least one endpoint has label \(i\)
has probability at most one. Summing the two patterns over the
three labels gives precisely the two-step slack. This proves
the lower bound by \(\Psi\).

To attain it, first couple the endpoint labels with their smallest
possible simultaneous same-label masses \(d_i=(p_i+z_i-1)_+\).
At most one \(d_i\) is positive. Put those masses on the diagonal
of the transport matrix and transport the residual off the diagonal.
If the residual total is \(u\), each residual row sum plus the
column sum of the same label is at most \(u\), by the definition
of \(d_i\). These are the only nontrivial transport constraints
for the off-diagonal graph. A single row sees every other column,
and any two rows see all columns. Thus the max-flow criterion
gives such a coupling, also when the residual is zero.

Write \(E_i\) for the event that either endpoint has label \(i\),
and \(m'_i=\min(m_i,p_i+z_i)\). Assign middle label \(i\) to mass
\(m'_i\) of \(E_i\), disjointly over the labels. To verify the
allocation criterion, a singleton event has mass
\(\min(p_i+z_i,1)\ge m'_i\). A pair of events with omitted label
\(j\) covers mass \(1-d_j\). If \(d_j=0\) the pair constraint is
automatic. If \(d_j>0\), the sum of \(p_i+z_i\) over the other
two labels is \(1-d_j\), which bounds their total request.
All three events cover probability one. Before this allocation,
preassign middle label \(j\) to \(\min(m_j,d_j)\) on the diagonal
event of the possible positive \(d_j\). This mass is at most
\(m'_j\), belongs only to \(E_j\), and subtracts equally from
capacity and request in each constraint involving \(j\).
The same allocation criterion therefore applies. One can split
each endpoint atom by an auxiliary uniform variable.

The remaining unassigned mass is exactly
\(\sum_i(m_i-m'_i)\). Put the missing middle mass of each label
on those events. For any label with \(m_i>m'_i\), its event
\(E_i\) is already exhausted by its matching allocation, so
the remaining assignment to it is middle-only. The total
both-endpoints-only mass is
\(\sum_i(d_i-m_i)_+=\sum_i(p_i+z_i-m_i-1)_+\).
This proves attainment of \(\Psi\) in the marginal problem.

Conditioning the Gaussian triple on its three radii preserves
the common rotation. Consequently the three conditional
label marginals are their respective circular widths. Applying
the lower bound for each radius triple and averaging gives
(ACR2). The minimizing coupling in the marginal problem is
only used to show sharpness among couplings. It is not assumed
to come from common angular assignments.

## Rigidity of a zero two-step return

The endpoint pair \((X_0,X_2)\) has a positive Lebesgue density,
and \(X_1=(X_0+X_2)/(2r)\). Suppose the return probability is
zero. For each cell \(A_i\), almost every pair \(x,y\in A_i\)
then has \((x+y)/(2r)\in A_i\). For a Lebesgue density-one point
\(w\) of \(A_i\), choose a small ball centered at \(w\) with
relative occupancy greater than \(1/2\). The intersection with
its reflection across \(w\) has positive measure. Hence the
convolution of the indicator of \(A_i\) restricted to that
ball with itself is positive at \(2w\). The convolution is
continuous, since the restricted indicator is in \(L^2\) and
translations are continuous there. It stays positive on an
open neighborhood of \(2w\). Fubini applied to the almost
everywhere pair rule puts \(A_i\) on almost all of the
corresponding neighborhood of \(w/r\). In particular
\(F(w/r)=F(w)\) for almost every \(w\), where \(F\) is the
original labeling. This uses all cells to cover almost every
\(w\).

The pair rule now gives \((x+y)/2\in A_i\) for almost every
\(x,y\in A_i\). The open union of all positivity sets of
\(1_{A_i\cap B_n}*1_{A_i\cap B_n}\), with arguments \(2w\),
agrees almost everywhere with \(A_i\). This follows by the
density-point argument for inclusion one way and Fubini for
the other. This open representative is midpoint convex.
Two balls about its points are filled almost everywhere by
label \(i\), so their overlap after reflection about the
midpoint gives a positive convolution there. An open
midpoint-convex set is convex by dyadic subdivision and
openness. Dilation by \(r\) preserves the representative
exactly, as the dilated and original open convex sets agree
almost everywhere. An open convex set equals the interior of
its closure, which justifies this last upgrade. Each
intersection with a ray from zero is an open interval in the
positive ray and invariant under multiplication by \(r\), so
it is empty or the whole ray. The three equal Gaussian masses
then give three contiguous planar sectors of angle \(2\pi/3\).
Thus the partition is the regular simplex up to orthogonal
maps, label permutations and null sets.

## An excluded family independent of angular placement

Fix any \(r>22/25\). Write \(v=1-e^{-t^2/2}\in(0,1)\) for the
Gaussian radial quantile. On \(\{nv\}<1/2\) give the circle
widths \(p^H=(2/3,1/6,1/6)\). Off that set give it widths
\(p^L=(0,1/2,1/2)\). These widths are exactly balanced and
allow arbitrary angular placement on each circle.

For this profile \(\Psi=2/3\) in the two patterns with
identical endpoint types and opposite middle type, and is
zero otherwise. The three Gaussian radial quantiles have a
joint density. Indeed condition on \(t=|X|>0\) and write
\(Z=(W,Y)\) in a frame with first axis \(X/t\), where \(W,Y\)
are independent standard normals. The endpoint squared
radii are \((rt\pm\sqrt{1-r^2}\,W)^2+(1-r^2)Y^2\).
The Jacobian of their two coordinates in \((W,Y)\) has
absolute value \(8r(1-r^2)^{3/2}t|Y|\), positive away from a
null set. Applying the quantile change of variables preserves
absolute continuity. For an integrable density on the cube,
the high and low indicators in each coordinate on this
uniform mesh have, in the limit, all eight joint pattern
probabilities \(1/8\). This follows first for continuous
densities by uniform continuity within the mesh cubes
and then by approximation in \(L^1\). Hence the left mean
in (ACR2) tends to \(1/6\).

For the minimal \(q\) and every \(r\) in this range,
\(W_T<3/(4\pi^2)<1/6\).
In fact (D0) gives \(N_T(\theta)\) as the sum of a linear term,
\(-3\theta^2/(4\pi^2)\), and a positive multiple of
\(g(\theta)^2-g(0)^2\) with \(g(\theta)=\arccos(\cos\theta/2)\).
On \([0,\pi/2]\), \(g''=3\cos\theta/(4-\cos^2\theta)^{3/2}\ge0\),
so the last term is convex. It follows that
\(W_T\le3(q^2-q)\theta^2/(4\pi^2)<3/(4\pi^2)\), since
\(q\theta<2\arccos(22/25)<1\).
Thus for sufficiently large \(n\), (ACR2) excludes the
entire angular class with the stated radial widths.

The case \(n=2\) is already excluded throughout
\([22/25,24/25]\) by a directed check with \(q=2\), including
the lower endpoint. To lower-bound the probability of opposite
middle and endpoint types, partition \(t=|X|\) and \(|W|\) into
intervals. Discard boxes without a fixed middle type. Given
a correlation slab and a retained box, bound the two horizontal
squared coordinates \((rt\pm\sqrt{1-r^2}|W|)^2\) from both sides.
For each pair of desired endpoint rings solve for an interval
of \(|Y|^2\) ensuring both endpoint types throughout the box.
These intervals for distinct ring pairs are disjoint up to
endpoints. Integrate their Gaussian masses exactly as differences
of error functions. Integrating over the absolute values of
\(W,Y\) is valid because \(W\mapsto-W\) swaps the endpoints
and \(Y\mapsto-Y\) leaves their radii fixed. Ignore all mass
not certified by these boxes.

The [Arb checker](check_three_cell_anchored_rotation_triples.py)
uses 32 slabs of width \(1/400\). It compares the lower bound
for \(\mathbb E\Psi\) to \(2N_T(\arccos r)-N_T(2\arccos r)\),
enclosing the two terms in opposite directions by monotonicity
at the correlation endpoints. It proves an exclusion margin
above \(1/25\) on each slab. Run it from the repository root with

    .venv/bin/python -B research/plurality-stability/check_three_cell_anchored_rotation_triples.py

This cut constrains large switches in radial presence. It
can vanish even for varying radial profiles, for example
when all widths stay between \(1/4\) and \(1/2\).
The qualitative zero-return rigidity concerns the actual
Gaussian assignment and cannot be inferred merely from
vanishing of the width-only lower bound.
