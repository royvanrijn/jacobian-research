# A near-flat pair and a straight score line at a Gaussian maximizer

At an actual nonsimplex balanced planar three-cell Gaussian
noise-stability maximizer, a pair cannot be arbitrarily close
to having parallel normals if a different adjusted pair score
is arbitrarily small on a fixed-length straight segment in a
bounded region. The exclusion is uniform on compact positive
correlation bands. It tests score equalities even on segments
where the corresponding pair is inactive.

The compactness step uses directional derivatives of the cell
indicators, allowing excess mass in the limit of the unsigned
tagged surface measures.
[The two-pair rigidity criterion and weighted normal matrices](THREE_CELL_TWO_PARALLEL_TAG_RIGIDITY.md)

## A single almost parallel pair in a maximizer limit

Let \(A^{(n)}\to A\) in Gaussian label distance, with all
\(A^{(n)}\) actual balanced planar maximizers and
\(r_n\to r\in(0,1)\). The limit is an actual maximizer at
\(r\). Fix an omitted tag \(e=(i,j)\) and unit vectors
\(v_n\to v\). Write \(\nu_{n,e}\) for the Gaussian tagged
measure, \(N_{n,e}\) for the normal, and \(a_{n,e}\) for the
positive normal score multiplier. Suppose
\[
       \varepsilon_n=\int_{\Sigma_{n,e}}
              a_{n,e}(v_n\cdot N_{n,e})^2\,d\nu_{n,e}
                                     \longrightarrow0 .
                                                               \tag{SL1}
\]
Then \(v\cdot N_e=0\) on the actual \(i,j\) interface of \(A\)
almost everywhere.

For each \(n\), orient both retained tags toward their common
label \(k\). Suppress \(n\), let \(s=v_n\cdot N\) be the
translation speed, and write \(s=g+h\), with \(g\) restricted
to the retained tags and \(h\) to the omitted one.
The first extra-coordinate form \(Q^{(1)}\) has \(s\) in its
operator kernel. Thus \(Q^{(1)}(g)=Q^{(1)}(h)\le
\|h\|_{L^2(a\,d\nu)}^2=\varepsilon_n\), since the interaction
operator is positive semidefinite. On the retained tags its
kernel is pointwise strictly positive. For the positive and
negative parts \(g_+,g_-\),
\[
  4r_n\langle g_+,K g_-\rangle
      =Q^{(1)}(g)-Q^{(1)}(|g|)\le\varepsilon_n .
                                                               \tag{SL2}
\]
On each compact disk the kernel has a uniform positive lower
bound on the retained product supports. The product of the
two retained flux masses on the disk therefore tends to zero.
[One-pair translation signs](THREE_CELL_DIRECTIONAL_INTERFACE_SIGNS.md#ordered-fibers-and-a-pair-with-parallel-normals)

The omitted flux tends to zero in total variation since
\(\int|h|\,d\nu_e\le \sqrt{\varepsilon_n}\,
(\int a_e^{-1}d\nu_e)^{1/2}\), with the reciprocal bounded
uniformly on the correlation band. The total retained flux
masses are bounded by the uniform Gaussian perimeter
estimate. Extract local weak limits of the positive and
negative retained flux measures. If both signs had nonzero
limiting measures, a disk containing compact sets of positive
mass for both would contradict (SL2). Thus one common sign
vanishes in the limit. The Gaussian distributional derivatives
of \(1_{A_i},1_{A_j}\) in direction \(v\) then have the same
weak sign, since they coincide up to the vanishing omitted
flux with the inward fluxes on the two retained tags.
The distributional passage follows from label convergence
and \(v_n\to v\). On the actual limiting \(i,j\) interface
the two measures have opposite densities with respect to
\(\nu_e(A)\). Their shared sign forces both densities to
vanish there, proving the claim.
[Uniform Gaussian perimeter and maximizer compactness](FINITE_REFLECTION_TEST_FOR_MAXIMIZERS.md#uniform-gaussian-perimeter-and-a-hermite-tail)
[Reciprocal-gradient bound (IB1)](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#a-global-matrix-bound-on-volume-flux)

## Uniform exclusion on score segments

Fix a compact correlation band \(I\subset(0,1)\), a
closed disk \(\overline B_R(0)\), and \(0<\ell\le2R\).
There is a \(\delta>0\) with the following property.
For every actual nonsimplex balanced maximizer in the
band, every two different tags \(e,f\), and every straight
segment \(L\) of length \(\ell\) in the disk,
\[
 \lambda_{\min}(G_e)\ge\delta
                 \quad\text{or}\quad
                 \sup_{x\in L}|V_f(x)|\ge\delta .
                                                               \tag{SL3}
\]
Here \(G_e=\int a_e N_eN_e^{\mathsf T}d\nu_e\), and
\(V_f=V_{f_1}-V_{f_2}\) is the adjusted score contrast on
tag \(f\). This also holds on longer segments in the disk,
by taking a length-\(\ell\) subsegment.

If (SL3) fails, pass to a sequence with both terms tending
to zero, the two tags fixed, and convergent segments,
correlations, and minimizing directions for \(G_e\).
Strong maximizer compactness and local simplex isolation
give a nonsimplex maximizing limit. Section (SL1)–(SL2)
makes its tag \(e\) flat. The adjusted scores converge
locally uniformly after passing to a subsequence of their
bounded centered prices. Thus \(V_f\) for the limit
vanishes on the limiting segment and, by analyticity,
on the full supporting line. The one-pair sign test
applied to the flat tag \(e\) makes the contrast of
every other pair strictly monotone along the common
tangent of \(e\). This follows from Gaussian smoothing
of a nonzero single-sign derivative. Nonvanishing uses
the full directional dependence of the third cell.
Consequently the full supporting line is transverse
to that direction and is the entire zero set of \(V_f\).
The actual \(f\) tag is flat too. The two-pair theorem
then makes the limit a simplex, the contradiction.
[Uniform local simplex comparison (B11)](POSITIVE_CORRELATION_CONTINUATION.md#an-interface-gap-implies-a-uniform-measurable-local-comparison)
[All-correlation three-cell interface gap](SIMPLEX_INTERFACE_SYMMETRY.md#reflected-kernels-close-the-three-cell-spectral-problem)
[Strict contrast monotonicity (FP1)](THREE_CELL_TWO_PARALLEL_TAG_RIGIDITY.md#a-strictly-monotone-contrast-in-a-transverse-direction)

There is also a uniform bound on the number of zeros
of \(V_f\) on a length-\(\ell\) segment in the disk when
\(\lambda_{\min}(G_e)<\delta\). In coordinates \(p+tu\),
\(|u|=1\), take \(t_0\in[0,\ell]\) with
\(|V_f(p+t_0u)|\ge\delta\). If \(b=\max I\), the entire
extension in \(t\) obeys
\[
 |V_f(p+zu)|\le1+\exp\!\left(
               \frac{b^2(\operatorname{Im}z)^2}{2(1-b^2)}\right).
\]
Here the price difference has absolute value at most
one and the unadjusted contrast is the smoothing
of a function bounded by one. Apply Jensen's formula
at \(t_0\) with a radius between \(2\ell\) and \(3\ell\)
avoiding zeros on its boundary. The segment lies
within radius \(\ell\) of \(t_0\), so its zero count
with multiplicity is at most
\[
 \frac{\log\!\left(
    [1+\exp(9b^2\ell^2/(2(1-b^2)))]/\delta\right)}{\log 2}.
                                                               \tag{SL4}
\]
[Complex Gaussian growth and Jensen counting](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#polynomial-growth-of-the-network)

## Exact lines and right contacts

Suppose two distinct adjusted pair contrasts vanish
on complete affine lines, each meeting a fixed disk.
For any candidate small-rank tag \(e\), one of those
two lines belongs to a different tag. Use a unit
segment of that line in the unit enlargement of the
disk and apply (SL3). Thus all three weighted normal
matrices of a nonsimplex actual maximizer in this
class are uniformly positive definite on the band.

In particular the conclusion holds for nonsimplex
actual right contacts with all three exact adjusted
reference score lines. It is uniform over their
orientations, since the reference lines meet the
origin. For compact simplex discrepancies the exact
reference lines follow from the exterior rays and
analytic continuation. The bound therefore requires
no common bound on the size of the compact discrepancy.
[Exact lines from compact simplex exterior agreement](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)
