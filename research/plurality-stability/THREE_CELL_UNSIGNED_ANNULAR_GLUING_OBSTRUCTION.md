# An exactly balanced obstruction to unsigned annular gluing

Let \(Y\) denote the centered regular planar tripod. Use noise
coordinates and the standard Gaussian convolution \(G\). There are
absolute \(c,C>0\) and \(R_0\ge1\) such that, for every
\(R\ge R_0\) and \(0<h\le1/10\), the ordinary partition below has
these properties.

* Every centered radial cut preserves all three Gaussian masses.
* Its pinned Euclidean cut is \(O(h^2/R)\).
* Its stationary pair-score residual on the binary interfaces is
  \(O(h/R^2+hR\exp(-cR^2))\). The unpriced winner violation
  is uniformly \(O(h/R^2+\exp(-cR^2))\), and the apex is an exact tie.
* Its truncated linear regret on the annulus
  \(B_{3R}\setminus B_{R/2}\) relative to every translated and
  rotated tripod is at least \(c h^2R\), for absolute \(c>0\).

Thus even after optimizing the comparison pose, an unsigned
annular charge \(R^{-1}L_{\rm ann}\) has size at least \(c h^2\),
where the pinned cut has size at most \(C h^2/R\). Exact radial
balance and small winner residual do not fix this loss. The
example tests gluing for near-stationary profiles. Global
maximality can impose further constraints.

## The deformation and exact balance

On each of the three reference rays use the same signed graph
height \(g_R(s)=h(\chi_0(s/R)+\chi_1(s/R))\), measured using
the counterclockwise normal. Set
\[
 \chi_0(t)=[1-64(t-3/4)^2]_+^3,\qquad
 \chi_1(t)=[1-16(t-3/2)^2]_+^3 .
\]
These two \(C^2\) bumps have disjoint supports in
\([5/8,7/8]\) and \([5/4,7/4]\).
Change precisely the labels in each strip between the old and
new graph, using the new graph's two sides. The three strips
are disjoint and stay in the corresponding reference binary
wedges. This produces an ordinary partition \(U_R\) differing
from \(Y\) only in \(B_{2R}\). It is equivariant under rotation
by \(2\pi/3\) and the associated cyclic label permutation.
Each centered annulus or ball therefore assigns exactly
one-third of its measure to each label, for every radial
ambient measure. In particular every opposite hard cut
against centered \(Y\) is balanced, and all cutoff mass
projections for this pose vanish.

## Pinned deficit and stationary residual

For one strip use the halfplane with the same pair line as
the first reference. The exact ordered binary cut increase is
\[
 \iint\phi(s-t)\{F(g_R(s)-g_R(t))-F(0)\}\,ds\,dt,
 \qquad F(c)=\int\phi(z)|c+z|\,dz .
\]
It is at most \(\phi(0)\int |g_R'|^2=O(h^2/R)\) since
\(F''=2\phi\le2\phi(0)\) and
\(\int |g_R(s+z)-g_R(s)|^2\,ds\le z^2\int |g_R'|^2\).
The missing spectator changes the reference contrast by a
function that vanishes on the pair line by reflection. Its
normal derivative on the strip is \(O(\exp(-cR^2))\):
all sources in the discrepancy between the two reference
contrasts lie outside the binary region, at distance at least
\(cR\), and the differentiated Gaussian is bounded by a
constant times a wider Gaussian. Thus its contribution to the
linear regret is \(O(h^2R\exp(-cR^2))\).
The interactions of distinct strips are bounded in magnitude
by \(O(h^2R^2\exp(-cR^2))\), using their separation and areas.
The exact quadratic deficit expansion proves
\(\mathcal J(U_R)\le C h^2/R\).

On the binary graph the halfplane-based score contrast is
twice the integral of
\(\Phi(g_R(s)-g_R(s+z))-1/2\) against \(\phi(z)dz\).
At each \(s\) subtract the integral of
\(\Phi(-z g_R'(s))-1/2\), which is zero by symmetry.
The Lipschitz bound on \(\Phi\) and Taylor's formula give
absolute error at most \(\phi(0)\|g_R''\|_\infty\).
In the collars \(s\ge R/2\) the omitted spectator and other
strips contribute at most \(C hR\exp(-cR^2)\).
For the spectator this follows by reflection and the same
normal derivative estimate wherever \(g_R\ne0\); wherever
\(g_R=0\) the reference contrast difference vanishes exactly.
For \(s<R/2\), the interfaces are unchanged, the reference
contrast vanishes on them, and all defects are at distance
at least \(cR\). Equivariance gives a triple score tie at
the unchanged apex. This proves the claimed residual bound.

For the uniform approximate winner claim, consider points within
distance \(R/100\) of a strip. They lie in its binary region,
and the actual scores differ from those of the corresponding
full binary graph by \(O(\exp(-cR^2))\), including the score
of the foreign label. The convolved binary contrast is
nondecreasing in the normal coordinate. On each side of the
graph it therefore violates its own winner inequality by
at most the absolute residue on the graph. Away from the
\(R/100\) neighborhoods all changes in the reference scores
are \(O(hR\exp(-cR^2))\), and the simplex scores have the
reference winner.

The boundary residual is genuinely nonzero. At the maximum
of the outer bump, \(s=3R/2\), one has \(g_R(s)=h\) and every
term \(\Phi(h-g_R(s+z))-1/2\) is nonnegative. For \(|z|\le1\)
the quantity \(h-g_R(s+z)\) is at least \(16hz^2/R^2\),
giving binary contrast at least \(c h/R^2\). The exponentially
small collar error cannot cancel it for large \(R\).
Cyclic equivariance forces the three price differences on
these three corresponding interfaces to be the same, which
is incompatible with their zero sum. Thus the example fails
exact priced stationarity.

The same scaling gives Gaussian examples. Choose
\(e=R^{-4}\), \(r=1-e^2/2\), and place \(U_R\) in physical
coordinates by scaling by \(e\). The coarse distance to \(T\)
is \(O(e^2hR)\), and \(r\) and the noise radius obey the
gluing guards for large \(R\). The exact Gaussian normalized
cut is still \(O(h^2/R)\). To see this, use the layer
comparison (WG4) on \(B_{2R}\). The Euclidean cut at scale
\(b\) has the same upper bound by the binary calculation
at that scale. A fraction at most \(O(e^2R^2)\) of the layers
cut any part of the support. Their nonnegative cut is at most
twice their Euclidean regret, which is \(O(h^2R)\) by the
normal Lipschitz bound in each strip. The layer error and
(WG4) add \(O(e^2h^2R^3)=o(h^2/R)\).
On the deformed collars the conditional Gaussian kernel
differs from the flat unit Gaussian by \(O(e^2R)\) in total
variation, so the Gaussian pair-score residual tends to zero
as well. The Euclidean estimate is uniform in \(h\) as stated.
For fixed \(h>0\) the exact Gaussian example also fails priced
stationarity for large \(R\), since \(e^2R=R^{-7}\) is smaller
than the lower boundary residual just proved.

## No single pose absorbs the annulus

For a reference tripod \(Y_{p,\theta}\) define the nonnegative
truncated linear regret on the annulus by
\[
 L^{\rm lin}_{p,\theta}=
 \int_{B_{3R}\setminus B_{R/2}}
   1_{\{U_R(x)\ne Y_{p,\theta}(x)\}}
   \min(1,\operatorname{dist}(x,\Pi_{ij}^{p,\theta}))\,dx ,
\]
where \(i=Y_{p,\theta}(x)\), \(j=U_R(x)\), and
\(\Pi_{ij}^{p,\theta}\) is the supporting pair line. The
Euclidean convolved score regret is bounded below by
\(L^{\rm lin}_{p,\theta}/5\), by translation and the reflected
row bound in (WG2).

First consider a nearby pose, \(|p|\le R/100\) and
\(|\theta|\le 1/100\), in the matching labeled frame.
In the coordinates of any outgoing ray and \(s\in[R,2R]\),
the reference interface is an affine graph \(\ell(s)\).
The strip between \(\ell(s)\) and \(g_R(s)\) lies in the
annulus. Both partitions use the two incident labels across
that strip. The perpendicular depth is
\(|t-\ell(s)|\cos\theta\). Its integrated truncated depth
is at least \(\tfrac13\Psi(|g_R(s)-\ell(s)|)\), with
\(\Psi(z)=\min(z^2,z)\).
On \([1,2]\) put \(\psi=\chi_1-\int_1^2\chi_1\).
It annihilates affine functions by symmetry about \(3/2\),
has \(|\psi|\le1\), and
\(\int\psi\chi_1=\operatorname{Var}_{[1,2]}(\chi_1)>1/50\).
For this last estimate use the two regions of lengths \(1/4\)
and \(1/2\) on which \(\chi_1\ge27/64\) and \(\chi_1=0\).
With \(E=\int_1^2\Psi(|h\chi_1(t)-\ell(Rt)|)\,dt\),
\[
 h/50<\big|\int_1^2\psi(t)(h\chi_1(t)-\ell(Rt))\,dt\big|
                    \le \sqrt E+E .
\]
Hence \(E\ge h^2/10^4\), and the annular regret is at least
\(h^2R/30000\) for these poses. This bound allows independent
affine graphs on each ray, a larger freedom than tripod poses.

Other poses have annular mismatch area at least \(cR^2\).
For \(|p|\le10R\) this follows by compactness after rescaling
the annulus by \(R\): equality of the labeled tripod with
the centered one on the annulus forces identical pair rays,
hence the same apex and rotation. The deformed partition
differs from the centered one by \(O(h/R)\) in these rescaled
area coordinates. For \(|p|>10R\), the disk lies in an angular
cone of width less than \(2\pi/3\) about \(p\), so at least one
label is absent there, whereas the deformed partition has
equal label areas in the annulus. The total area within one
unit of the three supporting lines is \(O(R)\). Removing
those strips gives the required order-\(R^2\) truncated
regret lower bound for all sufficiently large \(R\).
For the centered reference the inner bump also gives
\(L^{\rm lin}(B_R)\asymp h^2R\) and defect area
\(m_R\asymp hR\), so both lower terms of the weighted gluing
inequality have order \(h^2/R\) after normalization.

## The replacement scale

The exact binary graph energy charges slope variation, not
normal height. For this family a smooth cutoff \(0\le\eta\le1\)
in the tangential variable with \(\|\eta'\|_\infty\le C/R\)
and transition length \(O(R)\) splits \(g_R\) into
\(\eta g_R\) and \((1-\eta)g_R\). Both cut costs are
\(O(h^2/R)\) by the binary formula. Each of the two new
tripods remains cyclically equivariant, so this taper uses
ordinary exactly balanced competitors. The two binary cut costs
are bounded by
\[
  \phi(0)\left(2\int |g_R'|^2+4\int|\eta'|^2g_R^2\right)
\]
per ray: differentiate the two heights and use
\(\eta^2+(1-\eta)^2\le1\). The spectator and different-ray
errors are still \(O(h^2R^2\exp(-cR^2))\). A sharp gluing
replacement therefore has to keep the graph-energy cancellation
or an equivalent signed interaction. A fixed tolerance on
local score residuals, exact cut balance, and a fitted single
pose on the annulus cannot by themselves justify absorbing
the unsigned score-regret charge. A useful next estimate
would derive a comparable signed taper for arbitrary actual
winner collars from the same score equations and volume
constraints, without presupposing ordered graphs.

## Dependencies

[Gaussian normalized gluing and radius guards (WG1)–(WG5)](THREE_CELL_WEIGHTED_AVERAGED_GLUING.md)
· [The binary graph cut identity](THREE_CELL_NEAR_ONE_DISTRIBUTED_REPAIR.md)
· [Binary score and affine collar estimates](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
· [Signed taper gluing](THREE_CELL_NEAR_ONE_TAPERED_SHELL.md)
