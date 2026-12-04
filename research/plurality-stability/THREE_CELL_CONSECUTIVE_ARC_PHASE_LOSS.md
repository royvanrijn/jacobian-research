# Angular phase loss for consecutive arcs at the noise scale

Write angles in turns and let
\(k_\kappa(h)=e^{\kappa\cos(2\pi h)}/I_0(\kappa)\) on the centered period.
Fix \(0<\eta\le1/3\), \(\kappa\ge1\), and
\[
  \ell=\frac1{4\pi\sqrt\kappa}\le\frac{\eta}{8}.
\]
Suppose both circular partitions are consecutive arcs and all six widths
are at least \(\eta\). Let \(p,q\) be their labeled width vectors.
If \(\|p-q\|_1\le\ell/20\), their angular agreement is below the
independently aligned agreement by at least
\[
                  \frac{\sqrt\kappa}{3000}\,|p-q|^2 .
\]
This holds for arbitrary rotations and cyclic orders of the two partitions.
The comparison uses the full angular kernel. It applies to pairs
satisfying the stated arc and width hypotheses.

For \(0<L\le\ell\) put \(k_L(h)=(k_\kappa(h)-k_\kappa(L))_+\).
Both \(k_L\) and \(k_\kappa-k_L=\min(k_\kappa,k_\kappa(L))\) are
nonnegative and nonincreasing with angular distance. By circular
rearrangement, the full deficit is at least the deficit for \(k_L\).
Also
\[
                 k_\kappa(L/2)-k_\kappa(L)
                     \ge 8\kappa^{3/2}L^2 .
\]
Indeed \(\cos(\pi L)-\cos(2\pi L)\ge6L^2\) by
\(\sin u\ge2u/\pi\) on \([0,\pi/2]\).
The bounds \(I_0(\kappa)\le e^\kappa\sqrt{\pi/(8\kappa)}\)
and \(2\pi^2\kappa L^2\le1/8\) show that
\(k_\kappa(L)\ge e^{-1/8}\sqrt{8\kappa/\pi}\).
Multiply this by
\(e^{\kappa(\cos(\pi L)-\cos(2\pi L))}-1\ge6\kappa L^2\)
to get the claimed inequality.
[Short angular kernel estimates](THREE_CELL_NOISE_SCALE_ANGULAR_COHERENCE.md#the-directional-energy-controls-radial-agreement)

Let \(D_0\) be the zero-shift disagreement probability of the two
partitions. If \(D_0\le\ell/2\), each label has a point in the interior
of both of its arcs, since its overlap has length at least
\(\eta-D_0>0\). The common points determine the same cyclic order.
Lift the three matched endpoints and denote their displacements by
\(d_i\), with cyclic indexing. Between successive common points
the disagreement is exactly the length between the corresponding
endpoints, so \(\sum_i |d_i|=D_0\) and \(|d_i|\le\ell/2\).
A shift \(h\) of magnitude at most \(\ell\) produces disjoint
endpoint mismatch strips, because the original boundaries have
spacing at least \(\eta\). Thus the disagreement is
\(\sum_i |d_i-h|\), after choosing a sign for \(h\).
For the individually aligned arc pairs the two endpoint
displacements of label \(i\) are
\(\pm(d_i-d_{i-1})/2\). Their mismatch strips are disjoint
on the same shift interval. Summing half the symmetric
differences gives the aligned disagreement.

Put \(F(c)=\int k_\ell(h)|h-c|\,dh\), with turns as the integration
variable. It is even and \(F''(c)=2k_\ell(c)\).
The deficit for \(k_\ell\) is
\[
      \sum_i F(d_i)-\sum_i F((d_i-d_{i-1})/2).
\]
Apply strong convexity on \([-\ell/2,\ell/2]\) to
\(d_i,-d_{i-1}\) and sum. The resulting lower bound is
\[
 \frac{k_\kappa(\ell/2)-k_\kappa(\ell)}4
       \sum_i(d_i+d_{i-1})^2
 \ \ge\
 \frac{k_\kappa(\ell/2)-k_\kappa(\ell)}{12}|p-q|^2.
\]
Here \(q_i-p_i=d_i-d_{i-1}\), and
\(3\sum_i(d_i+d_{i-1})^2-\sum_i(d_i-d_{i-1})^2
=4(\sum_i d_i)^2\).
The kernel difference is at least
\(8\kappa^{3/2}\ell^2=\sqrt\kappa/(2\pi^2)\).

If \(D_0>\ell/2\), use \(L=\ell/16\). Shifting a consecutive
partition by \(h\) changes the disagreement by at most \(3|h|\).
The individually aligned disagreement is at most
\(3|h|+\|p-q\|_1/2\), using first the aligned zero-shift
comparison and then shifting the second set of arcs.
For \(|h|\le L\), the difference of the two disagreements
is at least \(\ell/2-6L-\ell/40=\ell/10\).
The mass of \(k_L\) on the interval \([-L/2,L/2]\) is at least
\(L(k_\kappa(L/2)-k_\kappa(L))\).
Hence the full deficit is at least
\(8\ell\kappa^{3/2}L^3/10=\ell/(327680\pi^3)\).
This is greater than
\(\sqrt\kappa\,|p-q|^2/3000\) because
\(|p-q|\le\|p-q\|_1\le\ell/20\) and \(\pi^2<10\).

For a radial family fulfilling these hypotheses on a measurable
set of radius pairs, integrate the stated pointwise lower bound
against the joint Gaussian radial law on that set. Circular
rearrangement makes the deficit on every other pair nonnegative.

## A quadratic fragmentation budget for actual maximizers

For centered arcs of widths \(a,b\), let \(J(h)\) be their pairing
against \(k_\kappa\) when the second center moves by \(h\) turns.
It is even, and its second derivative is a sum of two positive
and two negative translates of \(k_\kappa\), by differentiating
once at each endpoint. Therefore
\(J(0)-J(h)\le k_\kappa(0)h^2\). The consecutive-arc field in (NC6)
chooses a common sum of the three centers. For widths \(p,q\),
its center shifts have squares summing to \(|p-q|^2/12\).
Thus its pointwise deficit from independently aligned arcs is
at most \(k_\kappa(0)|p-q|^2/12\), as well as
\(\|p-q\|_1/3\) from (NC6).

At fixed circular widths an actual Gaussian maximizer can be
compared with that one common consecutive-arc field, which has
the same ordinary Gaussian masses. In the notation of (NC7),
the resulting self-loss comparison is

\[
 \iint\sum_i L_\kappa(F_{R,i})\,dP_\rho
 \ \le\
 \iint\min\left\{
       \frac56\|p_R-p_S\|_1,\
       \frac7{12}k_\kappa(0)|p_R-p_S|^2
       \right\}\,dP_\rho .
 \tag{CP1}
\]

Indeed the arc-pair polarization bounds half the sum of the two
self losses by the actual pair deficit plus half the sum of the
centered-arc difference norms squared. The difference of the
centered arcs is one sign and has \(L^1\) mass \(|p_{R,i}-p_{S,i}|\).
Its squared kernel norm is at most that mass by contraction and
at most \(k_\kappa(0)|p_{R,i}-p_{S,i}|^2\) by the kernel maximum.
Integrate the polarization, use symmetry in the radii, and apply
maximality against the chosen competitor. The linear and
quadratic bounds both apply to the sum of the two pair errors
before integration, giving their pointwise minimum in (CP1).
The budget holds for fragmented angular sections of the maximizer
and for widths on the boundary of the simplex.

[Common consecutive-arc competitor and angular self loss (NC5)–(NC7)](THREE_CELL_NOISE_SCALE_ANGULAR_COHERENCE.md#from-radial-agreement-to-a-single-angular-partition-on-each-circle)
