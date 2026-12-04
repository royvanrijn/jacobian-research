# An interior reversal for the full averaged stack value

Let \(L_{s,\rho}(A)\) be the mean stability of the three
quantile-stack orders in (BS5), at heat time \(s>0\) and
correlation \(0<\rho<1\). There are ordinary balanced planar
partitions arbitrarily close to the regular simplex \(T\),
equal to \(T\) outside a compact annulus, for which
\[
                         L_{s,\rho}(A)>L_{s,\rho}(T)
\]
at a fixed finite positive \(s\) and every sufficiently
large \(\rho<1\), with the rate threshold depending on the
chosen shape and time. For each such fixed \(\rho\), the
comparison has the opposite strict sign at \(s=0\) and at
all sufficiently large \(s\). Thus the sign of a full
averaged stack comparison can reverse twice on a single
balanced input.

## The Gaussian areas of smoothed graphs

Write \(u_i=P_s f_i\), \(v_i=\Phi^{-1}(u_i)\), and
\(\mathcal I(u)=\phi(\Phi^{-1}u)\).
The mean Gaussian interfacial perimeter of the three stack
orders is
\[
 \mathcal P_s(A)=\frac23\sum_i \mathcal B_s(f_i),\qquad
 \mathcal B_s(f)=\int\sqrt{\mathcal I(P_s f)^2+|\nabla P_s f|^2}\,d\gamma .
                                                                  \tag{SV1}
\]
Indeed each outside graph has density
\(\phi(v_i)\sqrt{1+|\nabla v_i|^2}\) over the base Gaussian
measure. Each index is outside in two of the three orders.
The two graphs in a fixed order are disjoint at every
finite base point.

For \(u=P_s f\), let \(v=\Phi^{-1}(u)\), \(a=\nabla v\) and
\(\mathsf H=\nabla^2v\). The derivative of the Bobkov area
functional is
\[
 \frac{d}{ds}\mathcal B_s(f)=
 -\int\frac{\phi(v)}{\sqrt{1+|a|^2}}
       \left(\|\mathsf H\|_{\mathrm F}^2
             -\frac{|\mathsf Ha|^2}{1+|a|^2}\right)d\gamma .
                                                                  \tag{SV2}
\]
For a derivation set \(g=\nabla u\),
\(Z=(\mathcal I(u),g)\) and \(F=|Z|\).
The equations \(\partial_s u=\mathcal L u\) and
\(\partial_sg=(\mathcal L-1)g\), where
\(\mathcal L=\Delta-x\cdot\nabla\), give
\((\mathcal L-\partial_s)F=|g|^2/F\) plus the sum of the
quadratic Hessian terms of \((u,g)\mapsto F\).
In that Hessian sum the term
\(\mathcal I\mathcal I''|g|^2/F=-|g|^2/F\) cancels the
first contribution. Each remaining term is
\(F^{-1}\) times the squared length of
\(\partial_j Z\) after orthogonal projection off \(Z\).
Since \(Z=\mathcal I(u)(1,a)\), the derivative of
\(\mathcal I(u)\) is removed by the projection.
The remaining projected square is
\(\mathcal I(u)^2(|\partial_j a|^2
                  -|\partial_j a\cdot a|^2/(1+|a|^2))\).
Integration against the Gaussian measure gives (SV2).

The scalar flow is the Bobkov functional considered by
[Carlen and Kerce, equation (1.7)](https://www.kerce.net/papers/on_cases_of_equality_in_bobkovs_inequlaity.pdf#page=3).

For convergence and differentiation, write \(h=e^{-s}\) and
\(\sigma=\sqrt{1-h^2}\). The quantile gradient bound is
\(|\nabla v|\le h/\sigma\). A second derivative bound is
\[
                 \|\nabla^2v\|_{\mathrm F}
                    \le C_d(h/\sigma)^2(1+|v|).              \tag{SV3}
\]
Indeed \(\nabla^2u=(h/\sigma)^2\mathbb E[(ZZ^\top-\mathrm{Id})
f(hx+\sigma Z)]\) for standard Gaussian \(Z\).
Each centered entry can be estimated on the smaller of the
event and its complement. At probability \(p\le1/2\),
Gaussian layer cake bounds its absolute integral by
\(C_d p(1+\log(1/p))\). Mills bounds give
\(p(1+\log(1/p))/\mathcal I(p)\le
 C(1+|\Phi^{-1}(p)|)\). Using
\(\nabla^2v=\nabla^2u/\mathcal I(u)+v\,a a^\top\)
proves (SV3). These estimates and the Lipschitz bound for
\(v\) make the right side of (SV2) integrable. The
derivatives of \(u\) through order three are bounded by
direct Gaussian differentiation on each closed interval
of positive heat times. The derivatives of \(F\) in
\((u,g)\) of first order are bounded by \(1+|v|\).
Thus \(\partial_sF\) is integrably dominated on such intervals.
To integrate \(\mathcal L F\), use compact smooth Gaussian
cutoffs and the symmetry of \(\mathcal L\). Its integral
vanishes on removing the cutoffs because \(F\) is bounded
and the displayed expression for \((\mathcal L-\partial_s)F\)
is integrable.

## Use the same late tensor as in Borell dissipation

For balanced \(f_i\), use \(q=\Phi^{-1}(1/3)\), \(I=\phi(q)\)
and the tensors \(B_i=C_i+(q/I)b_i b_i^\top\) in (BS3).
Mehler differentiation gives
\[
 \lim_{s\to\infty}h^{-1}\nabla u_i=b_i,\qquad
 \lim_{s\to\infty}h^{-2}\nabla^2u_i=C_i,\qquad
 \lim_{s\to\infty}h^{-2}\nabla^2v_i=B_i/I
\]
pointwise. To obtain the first two limits, shift and scale
the Gaussian integral in \(Z\) back to its source variable,
then use the \(L^1\) limits of its polynomial-weighted
densities. Formula (SV3) and \(|v_i(x)|\le |v_i(0)|+
(h/\sigma)|x|\) give domination of the scaled squared Hessian.
Therefore the integrand in (SV2), divided by \(h^4\), has
integral tending to \(\|B_i\|_{\mathrm F}^2/I\).
Also \(\mathcal B_s(f_i)\to I\), by bounded convergence.
Integration from \(s\) to infinity now gives
\[
               \mathcal P_s(A)
                 =2I+\frac{e^{-4s}}{6I}
                           \sum_i\|B_i\|_{\mathrm F}^2
                     +o(e^{-4s}).                           \tag{SV4}
\]

Choose a nonzero smooth \(H\) supported in a compact
subinterval of \((0,\infty)\) with zero mean under both
\(\Gamma(3/2,1)\) and \(\Gamma(2,1)\).
Such an \(H\) is any nonzero linear combination in the
common null space of the two means on three disjoint
smooth bumps. Rotate the actual circular simplex slices by
\(\epsilon H(|x|^2/2)\). The resulting partition is balanced,
ordinary, and equal to \(T\) off the annulus. The moment
formula giving (BS4) applies to any such \(H\), with
\(m_1,m_2\) its corresponding tilted second moments.
Both are positive, so
\(\sum_i\|B_i(A_\epsilon)\|^2<\sum_i\|B_i(T)\|^2\)
for sufficiently small nonzero \(\epsilon\).
Choosing any sufficiently large finite \(s\) after this
choice makes \(\mathcal P_s(A_\epsilon)<\mathcal P_s(T)\).

For completeness, the near-one stability asymptotic for
these stack graphs follows directly by integrating the
Gaussian midpoint. Put \(e=\sqrt{2(1-\rho)}\).
For a subgraph threshold \(v(x)\), conditional on the base
midpoint \(x\) and on the normalized displacement \((w,z)\),
the two outcomes differ on the interval of auxiliary
midpoints between \(v(x+ew/2)-ez/2\) and
\(v(x-ew/2)+ez/2\). Its length divided by \(e\) tends to
\(|\nabla v(x)\cdot w-z|\), and domination follows by the
Lipschitz bound on \(v\). The auxiliary midpoint density
tends to \(\phi(v(x))\) there. The expected absolute
linear Gaussian displacement is
\(\sqrt{2/\pi}\sqrt{1+|\nabla v(x)|^2}\).
For two disjoint graphs, at every fixed base midpoint and
displacement the two crossing intervals are disjoint for
small enough \(e\), since the thresholds are distinct at
that base point. The sum of the two single-graph
dominations still applies. Thus
\[
  \lim_{\rho\uparrow1}
    \frac{1-L_{s,\rho}(A)}{\sqrt{2(1-\rho)}}
          =\sqrt{\frac2\pi}\,\mathcal P_s(A).
\]
The strictly smaller area proves the stated stack value
gain for each chosen twist and time. At time zero the twist
is strictly worse by equal-width circular alignment. At
large time for each fixed \(\rho<1\), the simplex has the
strictly better centroid coefficient in (BS7). Continuity
gives both sign reversals.

[Joint stack dissipation, late tensor, and centroid tail (BS1–BS7)](THREE_CELL_JOINT_BORELL_STACKING.md)

## Numerical screen

Using the explicit polynomial \(H(t)=t^2-9t/2+3\) and
\(\epsilon=.035\), the area difference
\(\mathcal P_s(A_\epsilon)-\mathcal P_s(T)\) at \(s=.75\)
is approximately \(-3.74460\cdot10^{-5}\), agreeing across
two radial and angular meshes. The area computation
uses differentiated polar Fourier–Bessel integrals.
For the full value, two separately scrambled Sobol meshes
of size \(2^{17}\) give the following paired differences
at this same heat time. The sign of the twist was averaged
within each sample to cancel odd-order response. These
are floating-point results.

| \(\rho\) | \(L_{s,\rho}(A_\epsilon)-L_{s,\rho}(T)\) |
| --- | ---: |
| .998 | \(-1.13\cdot10^{-7}\) |
| .999 | \(+3.20\cdot10^{-7}\) |
| .9995 | \(+4.47\cdot10^{-7}\) |
| .9999 | \(+3.52\cdot10^{-7}\) |

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_borell_stack_perimeter.py
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_borell_stack_high_correlation.py --rates .998 .999 .9995 .9999 --times .75 --seeds 2027 5179 --exponent 17 --source 320 --modes 66 --grid 190 --correlation-nodes 100

A stack comparison restricted to actual maximizing inputs
remains open. A universal interior ordering based only on
ordinary balance, common endpoint geometry, or small
distance from the simplex fails.
