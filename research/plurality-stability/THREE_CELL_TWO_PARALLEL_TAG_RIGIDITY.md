# Two fixed pair directions force the Gaussian simplex

Fix \(0<r<1\). Let \(A\) be an actual balanced planar three-cell
Gaussian noise-stability maximizer. Suppose that on each of two
distinct pair interfaces the normals lie in a fixed unoriented
line almost everywhere. Then \(A\) is the centered regular
simplex. The two pairs may have many parallel components, and
the third pair may have curved arcs.

In fact one pair with a fixed normal direction and one open
straight regular arc on a different pair already suffice.

Relabel the fixed pairs as \(12\) and \(13\). Write
\(V_i=T_r1_{A_i}-\beta_i\) for the adjusted analytic scores,
whose strict winners agree with the partition up to null sets.
The pair interfaces carry positive Gaussian surface measure,
and their regular interiors consist of analytic arcs.
[Complete adjacency and the regular interface structure (G20)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)

## A strictly monotone contrast in a transverse direction

If the two fixed normal directions are parallel, a common
tangential derivative of \(1_{A_1}\) is zero. The cell then
depends on a single coordinate, which is impossible at
an actual balanced planar maximizer.
[Every cell uses both active directions](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#each-cell-uses-both-active-directions)

Suppose the two fixed directions are nonparallel. Choose \(v\)
tangent to \(13\). The one-pair sign test says that \(1_{A_1}\)
and \(1_{A_3}\) are monotone with the same sign in direction
\(v\), and \(1_{A_2}\) with the opposite sign. The test uses
the null translation speed \(v\cdot N\) in the first
extra-coordinate form. It vanishes on \(13\), and both
remaining tags have a strictly positive interaction kernel
when oriented toward their common label \(2\). Taking
absolute values of their speeds forces a single sign.
[The one-pair translation sign test](THREE_CELL_DIRECTIONAL_INTERFACE_SIGNS.md#ordered-fibers-and-a-pair-with-parallel-normals)

It follows that \(D_v(1_{A_1}-1_{A_2})\) is a one-signed
measure. It is nonzero because its density along tag \(12\)
is, up to orientation, twice the projection of that tag's
normal onto \(v\). This projection is nonzero by
nonparallelity, and the tag has positive measure. The
conditional Gaussian density \(p_\sigma\) with
\(\sigma^2=1-r^2\) gives
\[
  \partial_v(V_1-V_2)(x)
    =r\int p_\sigma(y-rx)\,dD_v(1_{A_1}-1_{A_2})(y).
                                                               \tag{FP1}
\]
The integral is finite since the pair measures have finite
Gaussian perimeter and the ratio of the conditional density
to the Gaussian density is bounded in \(y\) for fixed \(x\).
The density in (FP1) is strictly positive, so the derivative
is strictly of one sign at every observation.

## The common cell is a translated wedge

Choose an open regular arc of tag \(12\). The arc is straight,
since its continuous normal lies in one unoriented line.
On the arc \(V_1-V_2=0\), and analyticity makes the contrast
zero on its entire affine supporting line. That line is
transverse to \(v\). Every \(v\)-fiber therefore has one
zero at the supporting line, and strict monotonicity gives
the global signs on its two sides. Thus \(V_1>V_2\) is one
open half-plane.

Interchange \(12,13\). A direction tangent to \(12\) is
transverse to the line of an open regular \(13\) arc.
The sign test with common label \(3\) and the same
convolution argument prove that \(V_1>V_3\) is a second
open half-plane. These comparisons define the winner set
of label \(1\), including when a supporting line contains
dormant third-score ties. They continue the score levels
through any finite cusps without requiring the actual
interface arcs to continue through them.

The half-planes have nonparallel boundary lines, so their
intersection is a translated pointed wedge. This is
\(A_1\) up to null sets by the strict winner rule.
The translated-wedge rigidity theorem now gives the
centered regular simplex.
[One translated wedge determines the maximizing partition](THREE_CELL_TRANSLATED_WEDGE_RIGIDITY.md)

## One fixed pair and one straight arc

For the weaker hypothesis, relabel the globally fixed tag
as \(12\) and choose a tangent \(v\) to it. The one-pair
sign test makes \(1_{A_3}\) monotone in one direction along
the \(v\)-fibers and \(1_{A_1},1_{A_2}\) in the opposite
direction. Since cell \(3\) uses both coordinates, its
directional derivative is nonzero. Hence both
\(D_v(1_{A_3}-1_{A_i})\), \(i=1,2\), are nonzero
one-signed measures, with no cancellation between the
two terms. Formula (FP1) makes both score contrasts
strictly monotone along every \(v\)-fiber.

If tag \(i3\) has an open straight arc, its score contrast
vanishes on the full supporting line by analyticity.
Strict monotonicity makes this line transverse to \(v\)
and supplies a unique zero on each fiber. Thus every
regular interface point of tag \(i3\) lies on that line.
Its normal direction is globally fixed, giving two fixed
tags and the preceding rigidity conclusion.

## A uniform weighted normal-rank gap

For a tag \(e\), put
\(G_e=\int a_e N_eN_e^{\mathsf T}\,d\nu_e\) with
\(a_e=|\nabla(V_i-V_j)|\) on \(e=(i,j)\).
Given a compact band \(I\subset(0,1)\), there is
\(\delta_I>0\) such that at every nonsimplex balanced
maximizer in the band at least two of the three tags
satisfy
\[
                     G_e\succeq\delta_I I_2 .
                                                               \tag{FP2}
\]
In particular the assertion applies to nonsimplex
right contacts in the band.

Suppose instead that a sequence of nonsimplex maximizers
\(A^{(n)}\) at \(r_n\in I\) has vanishing smallest
normal eigenvalues on two tags. Relabel them \(12,13\).
Choose unit vectors \(v_{n,e}\) with
\(\varepsilon_{n,e}=\int a_{n,e}(v_{n,e}\cdot N_{n,e})^2
d\nu_{n,e}\to0\) for those two tags. Pass to a subsequence
with \(r_n\to r\), \(v_{n,e}\to v_e\), and \(A^{(n)}\to A\)
in Gaussian label distance. The uniform perimeter bound
and strong compactness of actual maximizers apply.
The limit \(A\) is a nonsimplex maximizer by the uniform
simplex isolation from the all-correlation local comparison
on this band.
[Uniform Gaussian perimeter bounds for maximizers](FINITE_REFLECTION_TEST_FOR_MAXIMIZERS.md#uniform-gaussian-perimeter-and-a-hermite-tail)
[Local comparison from the simplex interface gap (B11)](POSITIVE_CORRELATION_CONTINUATION.md#an-interface-gap-implies-a-uniform-measurable-local-comparison)
[The all-correlation three-cell gap](SIMPLEX_INTERFACE_SYMMETRY.md#reflected-kernels-close-the-three-cell-spectral-problem)

First fix either almost parallel tag \(e\) and suppress
the index \(n\). Orient the two retained tags toward
their common label. Let \(s=v_e\cdot N\) be the translation
speed using the corresponding orientations, \(g\) its
restriction to the two retained tags, and \(h=s-g\).
The first extra-coordinate form \(Q^{(1)}\) has \(s\) in
its operator kernel, so
\[
 Q^{(1)}(g)=Q^{(1)}(h)\le\|h\|_{L^2(a\,d\nu)}^2
                                                    =\varepsilon_e .
\]
The inequality follows from positive semidefiniteness
of the interaction. On the retained tags the interaction
kernel is pointwise positive. Write \(g=g_+-g_-\) with
\(g_\pm\ge0\). Then
\[
  4r\langle g_+,K g_-\rangle
          =Q^{(1)}(g)-Q^{(1)}(|g|)
          \le\varepsilon_e .
\]
On any fixed compact disk the product of the two retained
flux masses \(\int g_+\,d\nu\) and \(\int g_-\,d\nu\)
over that disk is therefore \(O(\varepsilon_e)\), by
the positive minimum of the retained kernel there.
This comparison uses the actual directions \(v_{n,e}\)
at step \(n\). The omitted flux satisfies
\[
      \int |h|\,d\nu_e
      \le \varepsilon_e^{1/2}
                  \left(\int a_e^{-1}\,d\nu_e\right)^{1/2}
      = O_I(\varepsilon_e^{1/2})
\]
by the reciprocal-gradient bound. Extract local weak
limits of the positive and negative flux measures on
the retained tags. One common sign vanishes in the limit:
if both limiting signs had positive mass in some
compact regions, their product on a disk containing
both would contradict the preceding estimate.
[Reciprocal-gradient bound (IB1)](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#a-global-matrix-bound-on-volume-flux)

The signed Gaussian distributional derivatives pass to
the limit by label convergence and convergence of the
directions. Thus along \(v_{13}\) the indicators of cells
\(1,3\) have one weak sign, opposite to that of cell \(2\).
Along \(v_{12}\) the corresponding statement holds with
common label \(3\). Omitted-tag flux tends to zero, so
these statements apply to the full limit derivatives.
Along \(v_{13}\), \(D_{v_{13}}(1_{A_1}-1_{A_2})\) is
nonzero by full directional dependence of cell \(1\)
and the opposite signs. Likewise
\(D_{v_{12}}(1_{A_1}-1_{A_3})\ne0\). The relation between
Gaussian and Euclidean distributional derivatives is
multiplication by the strictly positive density.
Equation (FP1) therefore gives strictly monotone
limiting \(12,13\) score contrasts along \(v_{13},v_{12}\),
respectively.

Next orient the two tags outward from cell \(1\), and
let \(m_e,\mu_e\) be weak local limits of
\(N_{n,e}\nu_{n,e},\nu_{n,e}\), respectively, with
\(|m_e|\le\mu_e\). The same reciprocal-gradient estimate
shows \(m_e=n_e\alpha_e\) for a fixed unit vector \(n_e\)
perpendicular to \(v_e\) and a signed scalar measure
\(\alpha_e\). The distributional identity of cell \(1\)
gives \(m_{12}+m_{13}=-\phi_2D1_{A_1}\). If the
directions \(n_{12},n_{13}\) were parallel, cell \(1\)
would depend on one coordinate. They are therefore
independent. Inverting this two-vector decomposition
makes both \(\alpha_e\) linear projections of the
cell boundary measure, which has no atoms. Neither
can vanish, since that would also make cell \(1\)
depend on one coordinate. This argument permits
extra unsigned tagged mass in the weak limit.

Take a further subsequence of the bounded score prices.
The adjusted contrasts \(F_{n,e}=V_{n,i}-V_{n,j}\)
and their first derivatives converge locally uniformly
to the corresponding contrasts \(F_e\) of \(A\).
On tag \(e\) of \(A^{(n)}\), \(F_{n,e}=0\) and
\(\nabla F_{n,e}=-a_{n,e}N_{n,e}\). In particular
\[
 \int |D_{v_{n,e}}F_{n,e}|\,d\nu_{n,e}
       \le\varepsilon_{n,e}^{1/2}
                   \left(\int a_{n,e}\,d\nu_{n,e}\right)^{1/2}
       \longrightarrow0
\]
by bounded score derivatives and perimeter. It follows
that \(\mu_e\), hence \(|\alpha_e|\), is supported where
\(F_e=D_{v_e}F_e=0\). The strict transverse monotonicity
proved above makes \(F_e=0\) a local analytic graph
around each such point. Some graph chart has nonzero
\(|\alpha_e|\)-measure. Its intersection with
\(D_{v_e}F_e=0\) has an accumulation point in the chart,
since \(|\alpha_e|\) has no atoms. The restriction
of \(D_{v_e}F_e\) to the analytic graph therefore
vanishes on an open arc. As \(\nabla F_e\ne0\),
that arc has fixed tangent \(v_e\) and is straight.

This gives a straight equality arc of each of the two
limiting contrasts. These arcs need only be score
equalities. By analyticity and the strict transverse
monotonicity they again give full lines and the two
half-planes whose intersection is \(A_1\). The limit
partition is therefore a simplex, which contradicts
its isolation from the approximating nonsimplex
maximizers. This proves (FP2).
