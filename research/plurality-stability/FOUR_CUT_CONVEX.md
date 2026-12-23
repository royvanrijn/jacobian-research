# Convex Gaussian cells at full centroid rank

A measurable partition has convex cells if every cell agrees almost
everywhere with a convex set. A facet contact is a relatively open patch
of a separating hyperplane in both cell closures. Write
\(U_i(x)=\Pr(\rho x+\sqrt{1-\rho^2}Z\in A_i)\) for standard Gaussian
\(Z\) and \(b_i=\mathbb E[Z1_{A_i}(Z)]\).

**Theorem (convex rigidity, FC1).** Let \(k\ge3,\ 0<|\rho|<1\). Suppose
a partition of \(\mathbb R^d\) into \(k\) positive-measure convex cells
has \(\dim\operatorname{span}\{b_i\}=k-1\). Suppose \(U_i-U_j\) is
constant on each facet contact between \(i,j\). Then the cells form
a regular simplex partition, up to orthogonal maps, unused dimensions,
labels and null sets. In particular all masses are \(1/k\) and every
contact constant is zero. No affine winning rule or incidence pattern
is assumed.

**Corollary (four-colour minimizers, FC2).** For \(d\ge3\), any global
minimizer of four-label collision at \(\rho=-1/3\), with unrestricted
masses, is tetrahedral if either of the following holds.

* All its cells are convex.
* It is invariant almost everywhere under a single dilation \(x\mapsto
  \lambda x\) for some fixed \(0<\lambda<1\).

Consequently, if the unrestricted [MAX-4-CUT endpoint](MAX_K_CUT_THRESHOLD.md)
strictly exceeds the tetrahedral value, some finite-dimensional global
minimizer must have a nonconvex cell and fail every such dilation symmetry.
This conclusion concerns a minimizer in a fixed dimension admitting
strict improvement. An arbitrary rule improving on the tetrahedron
need not satisfy the minimizing equations.

## Common directions of translation

Replace each cell by its closed convex representative. Positive measure
gives nonempty interior. The interiors are disjoint, the union is the
whole space since it is closed of full measure, and each set is the
closure of its interior. Choose a separating hyperplane for each pair.
Each cell equals the intersection of its \(k-1\) corresponding closed
half-spaces. Indeed its interior satisfies all the inequalities strictly,
and a point satisfying them strictly belongs to no other cell. Take
closures, approaching weak inequalities along segments from a strict
point. This proves polyhedrality without an assumption about the faces.

For a cell \(A_i\), let \(L_i\) be its space of invariant translations,
the common null space of the defining normals. For adjacent \(i,j\)
and \(v\in L_i\), the vector \(v\) is parallel to their separating
hyperplane. Along the line \(x+tv\) through a facet contact point the
function \(U_i\) is constant. On an open segment \(U_j\) is constant too,
by hypothesis. The Gaussian convolution is real analytic along the line,
as follows by allowing complex centres and dominating on compact sets by
a Gaussian times an exponential of at most linear growth. Hence \(U_j\)
is constant along the entire line, with a strictly positive value.

If any defining normal for \(A_j\) had nonzero product with \(v\), in
one of the two limits \(t\to\pm\infty\) the conditional probability of
its half-space would tend to zero. This contradicts the positive constant.
Thus \(L_i\subseteq L_j\) and reversing the roles gives equality. The
contact graph is connected. A generic segment joining two cell interiors
crosses the finitely many distinct separating planes one at a time,
avoiding all intersections of codimension at least two. Each change of
cell is then across a relatively open patch. This argument permits
coincident separating planes.

Write \(L\) for the common space. All first moments are perpendicular
to \(L\) by Gaussian independence. On the other hand each \(L_i\) has
codimension at most \(k-1\). The rank hypothesis forces
\(\dim L^\perp=k-1\). In the active space \(L^\perp\) every cell now
has exactly \(k-1\) linearly independent defining normals.

## A common apex and centring

In the active space each cell is an invertible affine image of an
orthant. Its whole facet for the constraint against \(j\) belongs to
\(A_j\). Indeed, at a relative interior point of that facet all other
constraints are strict. Crossing it slightly, only \(A_j\) can cover
the new points. Take closures and interchange \(i,j\) to see that the
two facets coincide. The apex of any one cell lies in every other
cell, hence on every separator. Independence forces a common apex \(p\).

Here we adapt the analytic continuation and opposite-ray argument of
[Heilman–Mossel–Neeman, Lemma 4.1 and Corollaries 5.1–5.2](https://arxiv.org/pdf/1403.0885).
Their flat-partition setup is reached only after the direction and
rank argument above. Write \(n\) for the inward unit normal of cell \(i\)
against \(j\). Choose \(\tau\) pointing from \(p\) into the relative
interior of their common facet. The score difference is constant on
\(p+t\tau\) for all real \(t\) by analyticity. For \(\rho t\to-\infty\)
both probabilities vanish, since \(-\tau\) violates a strict constraint
of each cone other than the shared constraint. For
\(\rho t\to+\infty\) only the normal constraint survives in each cone.
Dominated convergence gives the limiting difference
\[
  2\Phi\!\left((\rho-1)n\cdot p/\sqrt{1-\rho^2}\right)-1.
\]
It must be zero. All normals together span the active space, so \(p=0\).

## From facets to a regular simplex

For clarity we give the reflection argument for both signs, as in the
[stationary affine fan calculation](AFFINE_SIMPLEX_FAN_RIGIDITY.md).
For the shared plane \(H=n^\perp\), \(U_i-U_j\) vanishes everywhere on
\(H\) by analytic continuation. Writing \(f=1_{A_i}-1_{A_j}\) and
\(\sigma^2=1-\rho^2\), the tangential Gaussian convolution of
\[
                 g(z)=\int_{\mathbb R} f(z+tn)e^{-t^2/(2\sigma^2)}\,dt
                 \qquad (z\in H)
\]
therefore vanishes, since \(\rho H=H\). Thus \(g=0\) almost everywhere.
Indeed the bounded function defines a tempered distribution, and one
can divide by the nonvanishing Gaussian Fourier multiplier on every
smooth compactly supported frequency test.

For almost every \(z\in H\), \(g(sz)=0\) for almost every \(s>0\) by
Fubini. Substitute \(t=su\) and use homogeneity. The Laplace transform
in \(u^2\) of \(f(z+un)+f(z-un)\) on \(u>0\) vanishes at almost every
positive parameter, and thus everywhere by analyticity. More explicitly
the density after changing to \(w=u^2\) is bounded by \(1/\sqrt w\).
On the line of parameters \(1+i\xi\) uniqueness reduces to Fourier
uniqueness after multiplication by \(e^{-w}\). The two half-space
constraints now imply that reflection in \(H\) exchanges the two cells
up to null sets, hence exactly for their closed representatives.

There is one unit ray \(r_m\) common to the cells other than \(m\).
Indeed in any \(A_i\) with \(i\ne m\) this intersection is the ray
where all its constraints except that against \(m\) are equalities,
by the full facet identification above. The rays \(r_m\) for \(m\ne i\)
generate \(A_i\) and are independent. The reflection exchanging
\(A_i,A_j\) fixes all \(r_m\) with \(m\ne i,j\), so exchanges the
remaining two extreme rays. Every pair of distinct rays therefore has
the same inner product. Their Gram matrix has rank \(k-1\), so the
off-diagonal product is \(-1/(k-1)\). These cones give the regular rule
with sites \(-r_i\), proving FC1.

## Consequences at negative one third

Use [existence, purity and the first variation (M5)](NEGATIVE_VOTING_MINIMIZERS.md)
in fixed dimension. These three assertions hold at \(k=4\), independently
of the large-alphabet estimates in that note. Since the regular rule
is feasible, [the centroid exclusion (SC2)](FOUR_CUT_CAPS.md) gives
rank three and all four cells have positive mass. The chosen label
minimizes \(U_i\) almost everywhere. By continuity the two scores
coincide at every shared facet of convex representatives. Apply FC1.

For the dilation alternative, first turn a single dilation into full
homogeneity. No two scores are identical functions, since Gaussian
convolution is injective and the cells have positive measure and are disjoint
up to null sets. The tie sets of these analytic
functions are null. In polar coordinates almost every ray has no
identically tied pair and has the unique minimizing label almost
everywhere. On such a ray the scores are analytic through zero. Their
pairwise order is therefore constant and strict on some sufficiently
short positive interval, by the first nonzero Taylor coefficients.
For almost every radius the dilation identity holds at all its forward
iterates, and the winner condition holds there too. Iteration enters
that interval, forcing the same label almost everywhere on the ray.

Now \(U_i(0)\) is the standard mass of cell \(i\) by homogeneity. Every
label minimizes at zero by continuity along its rays, so these constants
agree. Gaussian differentiation and homogeneity give
\(\nabla U_i(0)=(\rho/\sigma)b_i\). Comparing the linear terms on each
winning ray shows that the chosen label maximizes \(b_i\cdot x\), since
\(\rho<0\). Rank three and \(\sum_i b_i=0\) imply affine independence,
so the winner is unique almost everywhere. These are convex cells.
Apply FC1 again. Alternatively the [balanced linear comparison (FO1)](FOUR_CUT_ORBITS.md)
now gives the same conclusion directly.

If a strict improvement exists, pad to at least three dimensions if
needed and take a minimizer in that fixed dimension. It too strictly
improves, so neither hypothesis of FC2 holds. This does not classify
partitions with curved boundaries and changing labels along rays.
