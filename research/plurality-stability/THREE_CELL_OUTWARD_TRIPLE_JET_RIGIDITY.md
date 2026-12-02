# Rigidity of regular junctions in an outward limit

Fix \(0<r<1\). Let \(A\) be an ordinary planar three-cell
partition with positive Gaussian masses and a stationary winner
rule for scores \(T_r1_{A_i}-\beta_i\), with constant prices
\(\beta_i\). In particular this includes actual balanced maximizers.
Put \(R_n=r^{-n}\). The outward partitions have label vectors
\(\mathbf1_A(R_n\,\cdot)\).

Suppose these partitions have a regular trivalent limit at a
point \(q\ne0\). Specifically, a fixed neighborhood of \(q\)
contains a single trivalent junction \(q_n\) of the rescaled
network for all sufficiently large \(n\), with \(q_n\to q\).
The three labeled arcs, in coordinates based at \(q_n\), are
graphs over the three limiting tangent rays on common short
intervals. The graphs converge in \(C^m\), including their
initial endpoints, to the three limit arcs based at \(q\).
All three limiting opening angles belong to \((0,\pi)\).
There are no additional jumps in this neighborhood.

If \(m\ge1\), the prices are equal and the limiting angles are
\(120^\circ\). If \(m\ge2\), every limiting wall height in its
own tangent coordinates has zero derivative of each order from
2 through \(m\) at \(q\). Moreover the physical junction
\(p_n=R_nq_n\) satisfies
\[
 |rp_n-p_{n-1}|=o(R_n^{1-m}),\qquad
 |p_n-R_nq|=o(R_n^{1-m}).                                  \tag{OJ1}
\]
For \(m=1\) the same displacement statements hold with \(o(1)\).

Consequently, a locally regular analytic outward limit on
the punctured plane cannot have any nondegenerate trivalent
junction. Here local regularity requires the stated \(C^m\)
convergence at every junction for each finite \(m\). The
conclusion uses analyticity of the limit arcs up to their
endpoints. No quantitative rate of convergence of those
graphs is assumed. The usual weak outward-limit theorem
does not by itself supply the local regularity hypothesis.
[Outward limits from the stationary winner rule](GAUSSIAN_OUTWARD_THRESHOLD_LIMIT.md)
[Stationary score equations for maximizers](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

## The two windows at a growing junction

Write \(\sigma=\sqrt{1-r^2}\) and \(b_n=rp_n-p_{n-1}\).
Then \(b_n/R_{n-1}=q_n-q_{n-1}\to0\). In a fixed physical
window centered at \(p_n\), the labels converge locally in
measure to the limiting tangent fan. This follows from
\(C^1\) convergence of the three graphs and their common
vertex. The same holds at \(p_{n-1}\).

Suppose \(|b_n|\to\infty\) along a subsequence. A fixed
physical window around \(rp_n=p_{n-1}+b_n\) can contain at
most one wall for all large \(n\). Indeed \(|b_n|=o(R_{n-1})\),
so its points lie in the same junction chart. There the
rescaled arcs have uniformly small slopes relative to their
distinct limiting tangent rays, and the distance between
two arcs at physical radii comparable to \(|b_n|\) is
bounded below by a positive multiple of \(|b_n|\).
If the distance to the nearest wall tends to infinity,
a subsequence of the source windows converges to a constant
label. Otherwise pass to a fixed pair and a convergent
bounded normal intercept. The slopes converge to that
wall's limiting tangent, uniformly on the needed physical
windows, giving a binary half-plane limit. These arguments
apply on every fixed compact window along the same
subsequence.

The exact conditional source at observation \(p_n+x\) is
\(rp_n+rx+\sigma Z\), with \(Z\) standard Gaussian in the
plane. Thus the limiting observation fan obeys the
winner rule obtained by smoothing the corresponding
source profile and evaluating it at \(rx\), with the same
prices. Passage to the limit follows from local label
convergence and Gaussian tail bounds. Each pair of prices
differs by less than one, since every label wins somewhere
and all conditional cell probabilities belong to \((0,1)\).
A constant source profile therefore has a constant winner.
For a binary half-plane source the three adjusted scores
depend on one coordinate only, and every pair difference
is a nonconstant affine combination of a Gaussian CDF
and a constant. The unique winner almost everywhere is
then invariant along the orthogonal direction. Neither
limit can have a nondegenerate observation tripod.
This proves boundedness of \(b_n\).

Along a subsequence \(b_n\to b\), the observation and source
profiles at their respective junctions converge to the same
fan \(F\). Its winner rule uses source means \(b+rx\).
For each pair \(i,j\), the adjacent labels on the forward
ray force their smoothed contrast to equal
\(\beta_i-\beta_j\) there. The smoothed contrast is real
analytic, so the equality holds on the full supporting
line. The reverse ray of \(F\) is strictly inside the third
sector, since both adjacent angles are smaller than \(\pi\).
Its limit gives \(\beta_i=\beta_j\).
The forward limit is the binary half-plane contrast
\(2\Phi(b\cdot N/\sigma)-1\), where \(N\) points into
label \(i\). This gives \(b\cdot N=0\) for every ray, hence
\(b=0\). At the vertex the three scores are tied.
Their limits are the Gaussian angular fractions of the
fan, so all opening angles equal \(2\pi/3\). We have
proved that \(b_n\to0\) without choosing a subsequence.
The relation \(b_n=R_{n-1}(q_n-q_{n-1})\) and a geometric
sum give (OJ1) for \(m=1\).

## Linearization on the three supporting lines

Assume \(m\ge2\). Choose the labeled regular tangent
tripod \(T\) with outgoing unit tangents \(\tau_e\), for
\(e\in\{1,2,3\}\), and left normals \(N_e=J\tau_e\),
where \(J\) rotates counterclockwise by \(\pi/2\).
Let \(d_e=e_i-e_j\) when \(i\) is the left label and
\(j\) the right label of ray \(e\), in label indicator
coordinates. Thus \(d_e\cdot d_e=2\),
\(d_e\cdot d_f=-1\) for \(e\ne f\), and the same
off-diagonal tangent and normal dot products are
\(-1/2\).

For each \(n\), use a common rotated coordinate frame at
both physical junctions so that the tangent to the first
source ray at \(p_{n-1}\) is exactly \(\tau_1\). The
rotations tend to the identity. Such a change still gives
\(C^m\) convergence in the scaled graph charts. For a
rotation through angle \(\theta\to0\), the new tangential
coordinate of a graph \(v\) is \(u\cos\theta+v(u)\sin\theta\).
Its derivative stays bounded below, and this change and
its inverse converge in \(C^m\) on a common shorter
interval. Denote the physical normal heights by
\(u^+_{n,e}(s)\) at \(p_n\) and \(u^-_{n,e}(s)\) at
\(p_{n-1}\). They vanish at \(s=0\) and the first source
linear coefficient is exactly zero. Express \(b_n\) in
this common frame as well.

Both physical graphs have Taylor polynomials at the
vertex on a common range \(0\le s\le cR_{n-1}\). At
orders \(1\le j<m\) denote their coefficients by
\(c^\pm_{n,e,j}\). The coefficient of degree \(j\) at
physical scale \(R_\ell\) is the corresponding rescaled
graph coefficient times \(R_\ell^{1-j}\), with
\(\ell=n\) or \(n-1\). Let
\[
 \epsilon_n=R_n^{1-m}+|b_n|+
            \sum_{e=1}^3\sum_{1\le j<m}
                         (|c^+_{n,e,j}|+|c^-_{n,e,j}|).
                                                               \tag{OJ2}
\]
All these terms tend to zero. Pass to a subsequence
where the normalized vector \(b_n/\epsilon_n\), the
normalized coefficients through order \(m-1\), and
\(R_n^{1-m}/\epsilon_n\) converge. Write \(b_*\) for the
vector limit and \(P^\pm_e(s)\) for the resulting
polynomial limits of \(u^\pm_{n,e}(s)/\epsilon_n\).
They have degree at most \(m\) and no constant terms.
The degree-\(m\) coefficients follow by the uniform
\(C^m\) convergence of the scaled graphs and Taylor's
formula. In particular the coefficient of \(s\) in
\(P^-_1\) is zero. The same Taylor bound gives
\[
 |u^\pm_{n,e}(s)|/\epsilon_n\le C(s+s^2+\cdots+s^m)
                \quad(0\le s\le cR_{n-1}).                 \tag{OJ3}
\]

Let \(k_\sigma\) be the planar centered Gaussian density
of variance \(\sigma^2 I\), and let \(H_\sigma\) denote
convolution with it. The pair contrast for \(T\) vanishes
on every full supporting line of that pair. Define
\[
 A_e(t)=\partial_{N_e}
          \bigl(d_e\cdot H_\sigma\mathbf1_T\bigr)(rt\tau_e).
\]
At the physical observation point on ray \(e\)'s actual
graph of coordinate \(t>0\), the source mean relative to
\(p_{n-1}\) is \(b_n+rt\tau_e+r u^+_{n,e}(t)N_e\).
The stationary pair score there is zero, since the
prices are equal. Subtract the score of \(T\) on its
supporting line and divide by \(\epsilon_n\).
The normalized limit yields
\[
 A_e(t)\big(b_*\cdot N_e+rP_e^+(t)\big)
  -\sum_{f=1}^3(d_e\cdot d_f)\!
     \int_0^\infty k_\sigma(rt\tau_e-s\tau_f)P_f^-(s)\,ds=0.
                                                               \tag{OJ4}
\]
The derivative tangential to the reference ray vanishes
by the full line equality. To justify the wall integral,
take a small common rescaled junction chart with the
three wall bands in disjoint narrow angles. The source
label difference there from \(T\) is the signed integral
over the transverse band from \(0\) to \(u^-_{n,f}(s)\),
with incidence \(-d_f\). No extra term occurs at the
vertex since all bands start at the common apex and have
disjoint interiors. A change of the source observation
inside that band integral tends to zero after division by
\(\epsilon_n\), by (OJ3) and Gaussian domination. One can
therefore take the band limit on bounded \(s\) and extend
it to \(s\ge0\) using (OJ3). The source region outside
the common chart contributes \(O(e^{-c'R_{n-1}^2})\)
for each fixed \(t\), negligible after normalization.
Formula (OJ4) is analytic in \(t\) and holds for all
real \(t\).

## The only polynomial perturbation is a common rotation

For the standard fan the distributional interface
derivative gives
\[
 A_e(t)=\sum_{f=1}^3(d_e\cdot d_f)(N_e\cdot N_f)
                   \int_0^\infty k_\sigma(rt\tau_e-s\tau_f)\,ds .
                                                               \tag{OJ5}
\]
The multiplier in this sum is two on the same ray
and \(1/2\) on either neighboring ray.
The one-dimensional factors of the Gaussian in the
integral have tangential mean \(rt\) on ray \(e\)
and \(-rt/2\) on the neighboring rays. Their normal
means have magnitudes zero and \(\sqrt3r|t|/2\),
respectively. Let \(p_\sigma\) denote the scalar
centered Gaussian density of standard deviation
\(\sigma\).

As \(t\to+\infty\), divide (OJ4) by \(2p_\sigma(0)\).
Only the same-ray contributions survive, and replacing
the integral on \(s\ge0\) by the full Gaussian expectation
costs an exponentially decaying error even for
polynomial integrands. This gives
\[
 b_*\cdot N_e+rP_e^+(t)
           -\mathbb E[P^-_e(rt+\sigma Z_1)]
                  =O(e^{-ct^2})\qquad(t\to+\infty),         \tag{OJ6}
\]
for some \(c>0\) after absorbing polynomial factors.
Here \(Z_1\) is a standard scalar Gaussian.
As \(t\to-\infty\), divide instead by
\(p_\sigma(\sqrt3rt/2)\). The two neighboring rays
now dominate, each with tangential mean \(-rt/2>0\).
The factor from ray \(e\) is exponentially smaller
because its negative tangential mean costs rate
\(r^2/(2\sigma^2)>3r^2/(8\sigma^2)\).
The off-diagonal incidences in (OJ4) change sign.
Thus
\[
 b_*\cdot N_e+rP_e^+(t)+
           \sum_{f\ne e}\mathbb E[P^-_f(-rt/2+\sigma Z_1)]
                  =O(e^{-ct^2})\qquad(t\to-\infty).         \tag{OJ7}
\]
Both left sides are polynomials, so the two identities
hold with zero error.

At the highest possible nonzero degree \(j\ge1\),
write \(a^\pm_e\) for the coefficients of that degree.
Equations (OJ6) and (OJ7) give
\[
  r a^+_e = r^j a^-_e,\qquad
  a^-_e+(-1/2)^j\sum_{f\ne e}a^-_f=0.                     \tag{OJ8}
\]
For \(j\ge2\) the matrix of the second equation has
eigenvalues \(1+2(-1/2)^j\) on constant triples and
\(1-(-1/2)^j\) on centered triples. Both are positive.
Thus all coefficients of degree \(j\) vanish.
For \(j=1\) only the constant triple remains. This is
the common rotation and vanishes in the chosen frame
because the first source slope is zero. Consequently
all \(P_e^\pm\) vanish. Equations (OJ6) then give
\(b_*\cdot N_e=0\) for all \(e\), hence \(b_*=0\).

This argument applies to every convergent normalized
subsequence. The summands in (OJ2) other than
\(R_n^{1-m}\) thus have total size \(o(\epsilon_n)\).
It follows that \(\epsilon_n/R_n^{1-m}\to1\),
that \(b_n=o(R_n^{1-m})\), and that every graph
coefficient through order \(m\), divided by
\(R_n^{1-m}\), tends to zero. Changing back to the
scaled graph coordinates shows that the limiting
tangent height derivatives of orders 2 through \(m\)
are zero. The rotated frames converge, so these
are the derivatives in the claimed limiting
tangent coordinates. Finally
\(q_n-q_{n-1}=b_n/R_{n-1}=o(R_n^{-m})\).
The sum over all later indices is \(o(R_n^{-m})\)
by geometric decay. Multiplying by \(R_n\) gives
the second bound of (OJ1).

## Exclusion for a regular analytic outward network

Assume now the outward partitions have an ordinary limit
\(B\) locally in label measure on the punctured plane.
Assume its interface is a locally finite embedded graph
there, with no endpoints except nondegenerate trivalent
vertices or ends at zero and infinity. The edge arcs
are real analytic, including their extensions through
any finite incident endpoint. At each vertex assume the
local \(C^m\) convergence above for all finite \(m\).
The scaling identity for consecutive outward partitions
passes to the local limit, giving \(B(rx)=B(x)\)
almost everywhere.

At any vertex all tangent height derivatives of order
at least two vanish by (OJ8). By analyticity up to
the endpoint, every incident edge agrees with its tangent
ray near the vertex. The identity theorem for a real
analytic arc makes the whole open edge straight.
Every connected component of the graph with at least
one vertex therefore consists of straight edges.
Indeed, any edge in such a component has an incident
vertex. To see this, connect an interior point of the
edge to some vertex by a path in the component. The
path must reach an endpoint of the edge in the graph,
since the interiors of edges are locally disjoint.

The union of the components with vertices is invariant
under dilation by \(r\). Its arclength measure \(\mu\)
is finite on compact annuli. Scaling the lengths of
geometric annuli gives \(\mu(B_R\setminus\{0\})=O(R)\)
near the puncture. This union is stationary for
Euclidean length against every vector field with
compact support in the punctured plane. Along each
edge the first variation is its endpoint flux, and
the three outgoing unit tangents at each vertex
sum to zero by their \(120^\circ\) angles.

Choose a smooth radially decreasing cutoff \(\psi\)
equal to one near the origin and zero outside a large
disk, and use the compactly supported radial field
\[
 X(x)=(\psi(r|x|)-\psi(|x|))\,e_r(x),
 \qquad e_r(x)=x/|x|.
\]
Its support is bounded away from the puncture. In the
radial derivative part of its first variation, changing
variables \(y=rx\) makes the integral of
\(r\psi'(r|x|)(\tau(x)\cdot e_r(x))^2\) equal that
of \(\psi'(|y|)(\tau(y)\cdot e_r(y))^2\), since
dilation sends arclength to \(r\) times arclength and
preserves the radial tangent projection. Those terms
therefore cancel. The remaining length integrand is
\[
 \frac{\psi(r|x|)-\psi(|x|)}{|x|}
             \bigl(1-(\tau(x)\cdot e_r(x))^2\bigr)\ge0 .
\]
Its integral must vanish. Varying the cutoffs forces
every tangent in this union to be radial. A trivalent
vertex at nonzero \(q\) cannot have three distinct
radial tangents. Thus this union is empty.
[Radial first variation for an exactly scale-invariant network](GAUSSIAN_EVENTUAL_DILATION_RIGIDITY.md#an-expanding-period-variation-forces-radial-tangents)

The comparison only uses the winner rule once the
regular limiting geometry is given. Establishing such
geometry, or excluding fractional and singular
outward limits by a different argument, remains a
global problem. The geometrically decreasing Gaussian
time steps underlying the usual outward limit are
related to multiphase threshold dynamics. The standard
flow convergence theorem assumes convergence of
time-integrated interfacial energies and does not
supply the regular junction convergence here.
[Laux and Otto, convergence theorem for multiphase threshold dynamics](https://arxiv.org/abs/1602.05857)
