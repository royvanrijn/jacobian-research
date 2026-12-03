# A shorter physical chart for the near-one comparison

The cutoff commutator only needs a buffered binary annulus
around its transition. Reducing the buffer and the chart on
which it is proved lowers the Gaussian density range in the
coarse test. The microscopic launch can then use its more
accurate physical junction bound at the resulting noise length.

## Shorten the annular graph input

In the hypotheses and proof of (R23), replace the graph interval
\([R/2,6R]\) by
\[
                         I=[R/2,5R/2],\qquad R=9 .               \tag{SP1}
\]
Keep the signed-strip chart through tangential radius one
about the junction, the same core slopes and heights, and
the exterior confinement from physical radius \(R/2\).
The \(C,O\) clipping is unchanged, since it is performed
only for \(R\le s\le2R\). In particular the inner profile
is still constant beyond \(3R\). The binary comparison
profiles used in the cutoff calculation are zero off \(I\).

The (R12) calculation uses a rectangle for each ray of
tangential extent \(I\) and normal half-width \(R/16\).
Any remaining commutator pair either has a transition
endpoint or connects the pure inner and outer regions.
A transition endpoint has tangential distance at least
\(R/2\) to \(I^c\). Its distance to the normal rectangle edges
is at least \(R/20\) by the stated height bound. A pure
inner point still has radius at most
\(\sqrt{1+1/16^2}R\) and a pure outer point radius at least
\(2R\). Thus the separated-pair bounds of (R16) apply with
the same separation. The binary terms on \(I\times I^c\)
only involve a transition endpoint, and the same conditional
Gaussian bound \(2\exp(-R^2/(12e^2))\) still applies.
On \(I^2\) the relative bounds of (R16) use paths entirely
in that interval, the lower radial bound \(R/2\), and the
upper bound \(6R\) in the density estimates. The shorter
interval preserves those estimates and the original
constants. The IMS budget in (R17) and (R23) also stays
the same. The exterior comparison requires the unbounded
tube confinement and the stated clipping on the
transition; it does not require the exterior to be a
graph beyond that transition. The anchored core
calculation and its closure use the constant tail
of the inner profile, not a graph for the original
competitor at larger radii. Consequently (R23) and
its equality case hold with (SP1).
[Cutoff commutator](THREE_CELL_NEAR_ONE_EXACT.md#localizing-the-comparison-in-the-graph-annulus)
· [Annular and separated-pair bounds](THREE_CELL_NEAR_ONE_RELATIVE_ERROR_BUDGET.md#annular-errors)
· [Relative comparison](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)

## A chart on physical \(B_{24}\)

Use (BC1) at \(\theta=6\cdot10^{-12}\), with its physical
\(\ell=10^{-100}\) and depth \(d_0=10^{-107}\theta\).
Replace its coarse mismatch target by
\(\gamma_2(A\ne T)\le10^{-378}\).
Run the coarse and reverse winner-set inclusion arguments
in \(B_{24.01}\); the phase-density tests use only \(B_{24.1}\).
On the latter ball \(\phi_1^{(2)}>10^{-128}\), since
\((24.1)^2/(2\cdot2.3)<127\) and \(\exp(2.3)<10\).
The new mismatch target is smaller than
\(10^{-128}c_{\rm den}d_0^2\), so the two-sided winner-set
error is \(d_0\) on \(B_{24.01}\).
The winding and microscopic triple test, then (BC1)'s
central and outer force propagation, give one triple
and the reference-oriented pair-normal bound \(\theta\)
on \(B_{24}\) by the same arguments. Every compared
physical point outside this main ball but needed in a
local proof lies within \(16\ell+d_0\) of it. The bounds
in (BC1) continue to use \(M=100\).

In the graph continuation (JD6) run the outgoing
graphs to vertex tangential coordinate 23, instead
of \(7R\). The relation
\(|n\cdot x|\le d_0\) at every active pair tie and the
vertex displacement bound ensure that each continued
point stays in \(B_{24}\).
The far normal segment now taken at \(s=23\) has opposite
labels on its two sides and omits the spectator by the
same sector inequalities. It has only one active zero
by the positive crossing argument. Every active graph
point in \(B_{22.9}\) has \(s<23\) and its continuation
identifies it with the outgoing graph. All the
required annular rectangles through \(s=5R/2=22.5\)
fit in \(B_{22.9}\), also after either the vertex
coordinate shift or the gauge rotation.
In the remaining phase regions outside the narrow
graph cones use radius \(2R\) instead of \(3R\) to
identify the labels. The same normal depth calculation
at radius \(2R\) suffices. The exact signed-strip
description through tangential radius one and (SP1)
follows. The usual gauge gives the unchanged post-gauge
tolerance \(6\cdot10^{-9}\); the remaining graph heights
and slopes satisfy the (R23) input. Exterior confinement
still uses the separate estimates (CF2) and (CF5).
[Prescribed-tolerance chart](THREE_CELL_NEAR_ONE_NUMERIC_BOUNDED_CHART.md#chart-transfer-with-a-prescribed-normal-tolerance)
· [Graph continuation (JD6)](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md#exact-bounded-graphs-from-an-oriented-normal-bound)
· [Exterior confinement](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)

## Recomputed launch and composition

Let \(0<e\le10^{-2990}\). The weighted rounding estimate
(PSR4) gives mismatch at most \(10^{-1200}\). This
supplies the shortened coarse chart and the separate
confinement hypothesis. Applying the phase-density
argument of (GS5) with this mismatch bound gives
physical junction norm at most \(10^{-592}\).

In the chart arm transfer, use \(S_{\rm ch}=10^{1146}\),
\(D=10^{1151}\), \(b_{\rm ch}=10^{1152}\); (SC1) gives
binary support strictly below \(10^{1146}\), and all
chart capacity and force comparisons remain valid.
Use the local fit test (LC2) with the same radius \(10^8\).
For (SC2) take \(R_{\rm a}=10^{1174}\), \(\Lambda=10^{-12}\),
and for the shell use \(h=10^{-626}\).
The actual rational expression for the binary support
bounds it below \(10^{1168}\), permitting this launch radius.
The graph and annular error checks here
use the same formulas (CB3)–(CB4) and (GS1)–(GS2) as
the short-collar proof. The shell budget is below \(h\).
The volume repair and midpoint flattening are (GS4)
and (GS6) with the new pivot bound; the resulting
\(\sqrt{\mathcal J}\) is below \(7\cdot10^{-626}\).
The local mismatch multiplier in (LC1) is
\(2000\cdot10^{12}\cdot10^{576}\), so (LC2) holds.
The shortened physical chart proof above therefore
supplies every input of (R23) and its equality statement.
As in (NT6), dimension reduction gives the Gaussian
result in every admissible dimension. The resulting
unrestricted interval, including uniqueness, is
\[
                    1-\tfrac12\,10^{-5980}\le\rho<1 .
                                                               \tag{SP2}
\]
The remaining loss in this composition is the
microscopic launch and its force and replacement
errors. The physical density test itself only asks for
mismatch \(10^{-378}\).
[Weighted coarse localization (PSR4)](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md#weighted-translation-repair)
· [Short collar](THREE_CELL_NEAR_ONE_SHORT_COLLAR.md)
· [Local fit (LC1)–(LC2)](THREE_CELL_NEAR_ONE_LOCAL_CHART_FIT.md)
· [Directed scalar ledger](check_three_cell_near_one_short_physical_chart.py)


## Exact midpoint drift for a binary graph

There is a relative estimate for the linear midpoint-density error
once the perturbation is a binary graph. In tangent and normal
coordinates \((s,x)\), let \(E_g=\{x\le g(s)\}\) and \(H=\{x\le0\}\),
where \(g\) is measurable, supported on \([-L,L]\), and
\(|g|\le1\). For each pair of endpoints use the ordered disagreement
indicator of the two-cell partition. Let \(\mathcal J_{\rm bin}(g)\)
be the integral of the difference from \(H\), under the Euclidean
unit pair kernel. Let \((M_t,M_n)\) be the integral of that same
difference multiplied by the tangent and normal coordinates of the
midpoint of the endpoints. All these differences are absolutely
integrable after the indicated subtraction.

Write \(\phi\) for the standard normal density and
\(F(c)=\mathbb E|Z+c|\) for \(Z\) standard normal. For a fixed tangent
pair \(s,t\) and a fixed normal displacement \(z\), the disagreement
interval in the first endpoint's normal coordinate has ends
\(g(s),g(t)-z\). Its length is \(|g(s)-g(t)+z|\). The mean normal
midpoint of the two endpoints over this interval is
\((g(s)+g(t))/2\), independent of \(z\).
The resulting identities are
\[
\begin{split}
 \mathcal J_{\rm bin}(g)
   &=\iint\phi(s-t)[F(g(s)-g(t))-F(0)]\,ds\,dt,\\
 M_n&=F(0)\int g+
    \tfrac12\iint \phi(s-t)[F(g(s)-g(t))-F(0)]
                                   (g(s)+g(t))\,ds\,dt,\\
 M_t&=\tfrac12\iint (s+t)\phi(s-t)[F(g(s)-g(t))-F(0)]\,ds\,dt .
\end{split}                                                     \tag{SP3}
\]
In particular the normal drift beyond the signed volume term
costs at most \(\|g\|_\infty\mathcal J_{\rm bin}(g)\).

The tangent drift costs at most \((L+15)\mathcal J_{\rm bin}(g)\).
On the support of the integrand \(|s+t|\le2L+|s-t|\).
When \(|c|\le2\), the identity \(F''(c)=2\phi(c)\) gives
\(\phi(2)c^2\le F(c)-F(0)\le\phi(0)c^2\).
Use \(|z|\phi(z)\le2\phi_{\sqrt2}(z)\) and the Fourier bound
\(1-e^{-\xi^2}\le2(1-e^{-\xi^2/2})\) for the quadratic
difference energy with the wider Gaussian kernel.
Thus the extra term beyond \(L\mathcal J_{\rm bin}(g)\)
costs at most \(2\exp(2)\mathcal J_{\rm bin}(g)<15\mathcal J_{\rm bin}(g)\).

For volume-neutral perturbations the linear normal contribution
\(F(0)\int g\) is zero. It also cancels in the sum of three individual
binary-arm terms if the oriented arm transfers are equal, because
the three cyclic simplex normals sum to zero. This last assertion
concerns the binary-arm terms in a splitting. A bound on the
remaining inter-arm interactions and an extension to arbitrary
tripod replacements are needed to use (SP3) in the microscopic
launch estimate.
