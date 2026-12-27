# Uniform quadratic stability of the planar tripod at high correlation

Write \(h=\sqrt{1-r^2}\), \(N(A)=1-S_r(A)\), and let
\(d(A)\) be the least standard Gaussian probability of disagreement
with a labeled centered regular tripod \(T\), allowing all orientations.
For ordinary measurable balanced three-cell partitions of the plane
there are absolute \(c,\delta>0\) such that
\[
 N(A)-N(T)\ge c h\,d(A)^2
 \qquad (.9335\le r<1,\quad d(A)\le\delta).                 \tag{1}
\]
For \(r\) sufficiently close to one the same conclusion holds
**without any distance condition**. The constants are existential.
The power and noise factor are consistent with the smooth repaired
translations in [DJ1](THREE_CELL_BALANCED_DISPLACEMENT_ENTRY_OBSTRUCTION.md).

In particular, a planar competitor anywhere in the unresolved interval
must stay a fixed positive distance from the entire tripod orbit.
There are no restrictions on its circular widths in (1). The argument
does not determine the size of this separation or exclude the distant
competitors throughout the interval.

A displaced core may lose two labels on every circle for many noise
lengths. We keep the core arbitrary and fit a translated tripod on
a single circle of small **physical** radius \(b\). Outside it the
radial variation of the widths must pay for returning to balance.
The sharp coefficient matters. Treating the three labels independently
would pay only three quarters of the leading cost. The common arc
endpoints supply the missing quarter. At the next order balance
leaves a strictly positive margin.

The fixed-partition error in [Heilman, Corollary 1.11 and Remark 1.12](https://arxiv.org/abs/1901.03934)
does not give (1) along moving partitions. We use the perimeter
limit only for the final passage from local to global near one,
via [Milman–Neeman, Theorems 1.1–1.2](https://arxiv.org/html/1805.10961v3)
and the [one-rate compactness proof](THREE_CELL_NEAR_ONE.md).
The main steps below are a sharp version of the
[exterior flux comparison DAC1](THREE_CELL_DISPLACED_CORE.md)
and an estimate for joining that comparison to a compact change.

## UQ1. The angular costs

Here \(R,S\) are physical radii, \(d\mu(R)=R e^{-R^2/2}dR\),
\(a=rRS/h^2\), and \(\omega\) is the joint radial probability.
Conditionally on \(R\), \(S=|(rR+hU,hV)|\) for independent
standard normals. Use turns and angular probability measure.
Put
\[
 k(t)=e^{a\cos(2\pi t)}/I_0(a),\quad s=(1+a)^{-1/2},\qquad
 \rho_a=e^{-a}I_0(a)\sim(2\pi a)^{-1/2}.
\]
The asymptotic follows by scaling the angle and dominated convergence.
For indicator vector slices \(F,G\) use the **full** kernel and put
\[
 P(F,G)=\tfrac12\left(V_a(F)+V_a(G)+\|F-G\|_k^2\right).
\]
Here \(V_a\) sums the self deficits relative to arcs of matching
masses, and the last term is the quadratic convolution pairing.
All three terms are nonnegative by circular rearrangement and
positive semidefiniteness. Use \(z_F=\int F-\mathbf1/3\), and let
\(H_F\) denote the independent centered-arc self agreement at
these widths less tripod agreement. If \(D_a\) denotes angular
disagreement, then
\[
 D_a(F,G)-D_a(T,T)=P(F,G)-(H_F+H_G)/2,\qquad
 0\le H_F\le C s .                                           \tag{2}
\]
This is polarization. Use convexity of the self agreement in
the widths from [AWC1](THREE_CELL_ANNULAR_WIDTH.md) and the
tripod's \(O(s)\) disagreement. When each fraction is at least
\(1/6\), \(H_F\le C e^{-c_1 a}|z_F|^2\) by [OWC1 (3)](THREE_CELL_ORIGIN_WIDTH.md)
for absolute \(c_1>0\). In estimates \(C\) and positive lower
bound constants may change.

For \(a\ge .9\), \(v=|z_F-z_G|\),
\[
 P\gtrsim\min(v^2/s,v).
\]
Indeed the self terms averaged dominate the self term at the
mean widths by convexity. Use the independent-arc difference
term of AWC1 and integrate its exponential on an initial segment
of length comparable to the smaller of the coordinate difference
and \(s\), as in [CWF1](THREE_CELL_CLIPPED_WIDTH_FLOW.md).
When all fractions are at least \(1/6\), as \(a\to\infty\)
and \(v/s\to0\) we have the sharper uniform estimate
\[
                   P\ge(1-o(1))v^2/(3\rho_a).                \tag{3}
\]
The independent difference term gives \((1-o(1))v^2/(4\rho_a)\).
In [BC1–BC2](THREE_CELL_ANGULAR_BOX_CUT_RIGIDITY.md) the width
threshold for this floor is bounded below by a positive constant
times \(s\). Each \(c_i\sim e^a/(2\pi^2)\) uniformly, so the loss
from independent alignment after normalization is at least
\((1-o(1))v^2/(12\rho_a)\), the quartic error being
\(O(av^4/\rho_a)\). This proves (3), including zero difference.

Write \(m(F,G)\) for the probability of a different label at
the **same** angle. For \(a\ge .9\),
\[
 m(F,G)\lesssim P+\sqrt{sP}
       +s\,1_{\{\text{some fraction below }1/6\}} .           \tag{4}
\]
First \(m\lesssim D_a(F,G)\) by comparing through a common
intermediate slice at a random angular shift of size at most
\(s/10\). For example compare \(F(t),G(t+l),F(t+l/2),G(t)\)
in order, taking \(l\) uniform on that interval about zero.
The three shift densities are dominated by a constant times \(k\).
This suffices by (2) if \(P\gtrsim s\) or a fraction is small.

For the other case use the adjusted arcs of
[AT3](THREE_CELL_ANGULAR_TILT.md). We recall details needed
when the slices need not be close to a given orientation.
For \(a\) large and \(P<c_0 s\) with \(c_0\) small, each
indicator differs from a matching arc by an error of \(L^1\)
norm \(O(\sqrt{sP})\), with zero mass on each of two semicircles
and integral of its absolute value times
\(\min(1,\text{distance to corresponding endpoint}/s)\)
at most \(CP\). For corresponding arcs the squared kernel norm
of the difference is at most \(CP\), by the kernel supremum.
Their endpoints are close, since masses and first moments are
close by the constant and first harmonics, and the masses are in
\([1/6,2/3]\). A strip of endpoint discrepancy of length \(l\)
contributes at least \(c\min(l^2/s,l)\) to the quadratic form.
Opposite strips interact at most exponentially in \(a\) times
the sum of squared lengths, by their separation. Thus each
discrepancy is \(O(\sqrt{sP})\). This proves (4) at high
concentration. On bounded ranges use [PN2 (3)](THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md):
the arc centered on the first moment has mismatch squared bounded
by a constant times the first moment deficit, by filling nearest
the endpoints against cosine. The sine at the endpoint is bounded
away from zero. The first and constant harmonics again compare
the two arcs, proving (4).

We use two further consequences. If the matching arcs for one
slice are close to the sectors of \(T\), they can be made into
a partition by moving endpoints \(O(\sqrt{sP})\): each gap or
overlap is bounded by the summed mismatch. The same conclusion
holds for masses in \([1/6,2/3]\) and sufficiently small mismatch
without prescribing \(T\). Indeed any limit as mismatch tends
to zero is an arc partition by compactness, with distinct boundary
points, so the same gap and overlap argument applies.
Also the adjusted-arc replacement in a cut costs \(O(P)\)
at any other concentration \(a'\) comparable to \(a\). As in AT3,
the coefficient of an indicator against any opposite slice has
bounded supremum and Lipschitz constant \(O(1/s)\), so one subtracts
its endpoint value on each semicircle. This last assertion uses
the high-concentration, small-\(P\) case.

## UQ2. Radial paths and very small defects

For any radial family of slices \(F_R\),
\[
 \iint m(F_R,F_S)d\mu(R)d\mu(S)
       \lesssim h^{-1}\iint m(F_R,F_S)d\omega .               \tag{5}
\]
Take steps of angle \(\alpha=\arccos r\) on a unit sphere
from a point to an orthogonal point. Use a great circle up to
one step before passing \(\pi/2\), then choose the last point
on the equator at distance \(\alpha\) from the penultimate
point, possible on the two-sphere. Apply these coefficient
vectors to three independent planar Gaussians. The ends are
independent and successive pairs have correlation \(r\).
Use the triangle inequality. We also use
\(\iint s\,d\omega\lesssim h\) by Cauchy–Schwarz and
\(\int d\mu/R<\infty\).

Suppose (1) fails. Along a sequence write \(d=d(A)>0\),
choose a minimizing \(T\) and assume
\[
          d\to0,\qquad N(A)-N(T)\le o(hd^2).                 \tag{6}
\]
First exclude \(d=o(h^2)\). The scores and all band shortfalls
in [AT1–AT2](THREE_CELL_ANGULAR_TILT.md) tend to zero by the
density bounds there. Their proof of (4) applies since the
positive part of the deficit is \(o(h^2)\). Thus AT5–AT6
apply through the final lower bound, which did not use the
sign again. In their notation \(C\) is the repaired partition
in the shifted frame, \(u\) is the displacement, \(\Delta\)
the radial mass repaired, and
\[
 E=N(C)-N(T)+h^2|\eta_C|^2,\qquad E+hu^2+\Delta=o(hd^2).
\]
Indeed the coefficient of \(E\) after paying \(.02h^2J\)
is bounded below by \(1-.02/.037\). For zero shift use (3)
and (8) there directly. The OWC1 floors hold for \(C\).

We detail the distance estimate in this frame. For \(R,S\ge h\)
the full \(P\) is bounded by a constant times the one in AT1,
since the remaining constant eigenvalue \(1-1/I_0(a)\) there
is bounded below. By AT1 (3) and its retained far tail term,
\[
 \iint_{R,S\ge h}P\,d\omega+
 \int_{R\ge16,\ \min P_i(R)<1/6} (h/R)d\mu \lesssim E .
\]
Here and below \(P_i(R)\) denotes a circular fraction.
The conditional average of \(s\) at \(R\ge h\) is \(O(h/R)\)
by the Gaussian radial law. Thus the same-angle integral on
that square is \(O(E+\sqrt{hE})\) by (4).
Extend the slices below \(h\) by one common slice chosen on
\([h,2h]\) with scaled density proportional to \(x e^{-x^2/2}\),
\(x=R/h\). The expected crossing cost is bounded by a constant
times the same square cost: the joint density in scaled variables
is \(h^2 I_0(rxy)d\nu(x)d\nu(y)\) with \(d\nu=x e^{-x^2/2}dx\),
and \(I_0\) increases. By (5) the independent average mismatch
on \(R,S\ge h\) is \(O(\sqrt{E/h})\).

To include \(R<h\), compare to the same random slice on
\([h,2h]\). For \(x<1,\ 1\le y\le2\) the mismatch is bounded by
\[
 C\left(|z(x)|+|z(y)|+
       \sqrt{(V_a(F_x)+V_a(F_y))/x}+|u(F_x)-u(F_y)|\right),
\]
where \(u(F)\) denotes angular first moments. Indeed outside
the mass range use the width terms, otherwise use PN2 and
cosine filling as above. The first harmonic controls \(x\)
times the squared moment difference, and
\(h^2\int x|z|^2d\nu\lesssim E\). Therefore the integral
with the inner marginal and that random slice law is
\(O(h\sqrt E)\) by Cauchy–Schwarz and \(\int d\nu/x<\infty\).
For the rest of the comparison through the random slice,
its density relative to \(\mu\) is \(O(h^{-2})\), compensated
by the inner mass. This proves independent average mismatch
\(O(\sqrt{E/h})\) on all radii.

On the fixed annulus \([1,2]\) the average self deficit against
a conditional second radius in \([1/2,3]\) is \(O(E)\), with
conditional probability bounded below. Select a slice there
with self deficit \(O(E)\) at such a concentration and average
mismatch to the partition \(O(\sqrt{E/h})\). Its widths are
within \(O(\sqrt{E/h}+u+\Delta)\) of thirds by original balance.
Since \(E=o(h)\), the arc approximation of UQ1 (or the bounded
concentration version) gives a tripod within that same order,
moving endpoints to restore thirds. Undoing the repair and
translation costs \(O(\Delta+u)\), by the Gaussian density
shift and crossing three lines. Hence \(d=o(d)\).

We may now take \(h\to0,\ d\gtrsim h^2\) on a subsequence.
In particular errors smaller than any power of \(h\) are harmless.

## UQ3. Paying for missing labels outside a fixed disk

Write \(F_R\) for the actual slice and \(z(R)=z_{F_R}\).
Allow \(b\) to vary in any fixed compact interval of positive
radii. Use
\[
 P_{RS}=P(F_R,F_S),\quad P_b=\iint_{R,S\ge b}P_{RS}d\omega,
 \qquad B_b=hd^2+P_b .
\]
By (2), (6), and \(\int |z|d\mu\lesssim d\), the global integral
of \(P\) is \(o(h)\). In fact \(H_F/s\le C\) and this ratio
tends to zero in probability, while \(s/h\lesssim1/\sqrt{RS}\)
has bounded \(L^{3/2}\) norm by the marginals.
We claim
\[
 \int_{R\ge b,\ \min P_i(R)<1/6}\frac hR d\mu=o(B_b),\qquad
 \iint_{R,S\ge b} H_{F_R}\,d\omega=o(B_b).                   \tag{7}
\]
The second follows from the first by (2) and the exponential
bound. We give the absorption argument for the first.

On any fixed \([b,K]\) and for any fixed threshold below
\(1/3\), the measure of radii failing it is \(o(P_b/h)\),
meaning bounded by a vanishing multiple of \(P_b/h\).
To see this take a fixed small length \(\lambda>0\). For each
radius compare to a radius further out by a uniform distance
in \([\lambda,2\lambda]\). The latter widths are close to
thirds except with probability \(o(1)\), uniformly, by \(d\to0\)
on the enlarged compact interval. Subdivide the distance into
\(n=\lceil 2\lambda/h\rceil\) equal increments. The integrated
squared difference of the two width vectors in Lebesgue radius
and this random distance is bounded by \(C_K\lambda P_b/h\).
Indeed if \(v_j\) are the increment norms, the squared difference
is at most
\[
 2nh\sum_{v_j\le h} v_j^2/h + C\sum_{v_j>h}v_j ,
\]
using bounded total endpoint difference to truncate the large
part. At each step the joint density of the two positions is
at most \(C/h\) by change of variables, dominated by \(C_K\)
times the radial pair density there. That density is bounded
below by \(c_K/h\) at separations at most \(h\) by the Bessel
asymptotic. Use UQ1 and sum, then send \(\lambda\) to zero.
All constants here are uniform for the given range of \(b\).

For the far tail put \(p(R)=(.2-\min P_i(R))_+\).
Use a Lipschitz ramp \(\xi\) from zero at \(K\) to one at
\(2K\), constant beyond, with \(K>20+2b\). On pairs with
\(\min(R,S)\ge.65\max(R,S)\), integrate
\(\operatorname{sgn}(R-S)\xi(R)p(R)^2\).
By the drift estimate [AWC3 (7)](THREE_CELL_ANNULAR_WIDTH.md)
the conditional signed mean on comparable pairs is at least
\(c\min(hR,1)\) for \(R\ge K\).
In the symmetrized difference, the ramp variation costs
\(o_K(P_b)\) for fixed \(K\). Indeed both radii then lie in
\([.65K,4K]\), the mean absolute step is \(O_K(h)\)
and the compact estimate applies with threshold .2.
On comparable pairs with maximum at least \(K\),
\[
 |p(R)^2-p(S)^2|
 \lesssim P_{RS}+s(p(R)^2+p(S)^2)
\]
by UQ1, using Young on increments at most \(s\). Both endpoints
exceed \(b\). Consequently
\[
 c\int_{R\ge2K}\min(hR,1)p^2d\mu
 \le C P_b+C\int_{R\ge2K}(h/R)p^2d\mu+o_K(P_b)
\]
with absolute leading constants, using the compact estimate
again below \(2K\). For fixed large \(K\) and small enough \(h\),
the ratio \(\min(hR,1)/(h/R)\) is at least \(K^2\) above
\(2K\). Absorb, then let \(K\) tend to infinity. A fraction
below \(1/6\) gives \(p\ge1/30\), proving (7).
In particular (4) yields
\[
 \iint_{R,S\ge b}m(F_R,F_S)d\omega \lesssim \sqrt{h B_b}.      \tag{8}
\]

We also need tightness of the signed mass on the scale
\(t_b=\sqrt{B_b/h}\). With the same ramp, use \(|z|\) instead
of \(p^2\). The difference term costs \(O(\sqrt{h B_b})\)
by (8). The ramp term costs \(O((h/K+h^2)d)\) since
\(\mathbb E[|R-S|\mid R]\le Ch+h^2 R\). For fixed \(K\)
and small \(h\) the drift above \(2K\) is at least \(c hK\).
Hence
\[
           \limsup \int_{R\ge2K}|z|\,d\mu/t_b\le C/K.        \tag{9}
\]

## UQ4. Selecting and matching the cut

Fix a small absolute \(b_0>0\) to be chosen at the end.
Select \(b\in[b_0,2b_0]\) and set \(B=B_b,\ t=t_b\).
We have \(d\le t=o(1)\). With \(L=\log(1/h)\), we can require
\[
 \begin{split}
 m(F_b,T)&=O_{b_0}(d),\\
 V_*:=\mathbb E[1_{|S-b|\le hL}P_{bS}\mid R=b]
     &=o(h),\qquad hV_*=o(B).
 \end{split}                                                  \tag{10}
\]
Indeed the first property holds on at least three quarters of
the interval by Markov. The second follows outside a set of
vanishing length by the global \(o(h)\) estimate. For the last,
the nonincreasing \(B_y\) varies between \(hd^2\gtrsim h^5\)
and \(O(h)\). Apart from a set of vanishing length
\(B_{b-hL}\le2B_b\), by integrating the difference of the two
logarithms. Also \(|B'_y|\) dominates twice the marginal density
times the row integral over \(S\ge y\) almost everywhere
(in fact equality holds). For the row below \(b\), divide
each pair by \(B_{\min(b,S)}\) and exchange the order of
integration. Thus on the retained cuts the integral of
\(V_*/B_b\) in \(b\) is \(O_{b_0}(\log(1/h))\), proving (10).

Fit a consecutive arc partition \(I\) to \(F_b\) by UQ1 with
some \(S\) in the window having \(P_{bS}\le C_{b_0}V_*\).
Then \(m(I,F_b)\lesssim_{b_0}\sqrt{h V_*}=o(t)\).
Its three endpoints are near the reference rays by (10).
There is a translated and rotated regular tripod \(Y=T'+q\)
with exactly this trace on radius \(b\). Indeed a ray with
unit normal \(n_i\) moves in angle by \(\arcsin(n_i\cdot q/b)\)
in addition to the rotation, with the normals in the rotated
frame. The derivative in the rotation and \(q/b\) is invertible
since the three normals sum to zero and span the plane.
Thus \(p=|q|=O_{b_0}(t)\), and with \(k_0=3/(2\sqrt2\pi)\),
\[
 |z_I|=k_0 p/b+O((p/b)^2),\qquad
    h^{-1}\int_b^{b+Ch}|z(R)-z_I|dR=o(t)                     \tag{11}
\]
for every fixed \(C\). The first formula uses the cyclic
difference of the three turns, multiplying the squared norm
of the zero-mean increments by three, and
\(\sum(n_i\cdot q)^2=3p^2/2\). The second follows from the
conditional density lower bound and
\(|z(R)-z(b)|\lesssim P_{bR}+\sqrt{hP_{bR}}\), since
\(V_*=o(h)\), \(V_*=o(t^2)\).

Let \(U\) agree with \(A\) inside \(b\) and with \(Y\) outside.
For a partition \(Z\), write \(D_Z(R,S)\) for its conditional
angular disagreement. We claim
\[
 \iint_{R<b\le S}[D_U-D_T]d\omega\le o(B),\qquad
 \iint_{R<b\le S}[D_A-D_T]d\omega\ge-o(B).                    \tag{12}
\]
Pairs crossing farther than \(hL\) in either radius cost less
than every power of \(h\), by the conditional normal starting
at the smaller radius. Inside the window the marginal crossing
measure in \(R\) is bounded by \(C_{b_0} h\) times the conditional
law at \(b\). Indeed the density at \(b+hv\) conditional on
\(b\) is comparable to \(h^{-1}e^{-v^2/2}\) for \(|v|\le L\)
by the Bessel asymptotic. The crossing probability from \(R<b\)
is at most \(e^{-(b-R)^2/(2h^2)}\). The same domination holds
on the other side by the reverse triangle bound at \(rS\),
since the correction to the squared exponent is \(O_{b_0}(hL)\).
Consequently the integral of \(P_{Rb}\) on these crossings
is \(O_{b_0}(hV_*)\). Failed \(1/6\) floors at either end have
crossing measure \(O_{b_0}(hV_*)\) by the width difference
bound and (10). This proves the second claim by (2).

For the first claim we detail the upper bound on the same window,
suppressing fixed \(b_0\) in constants:
\[
 D_a(F_R,Y_S)-D_a(T,T)
       \le C\big(P_{Rb}+ V_*+p^2(S-b)^2/h\big)+O(e^{-c/h^2}).
\]
If \(P_{Rb}\ge c_0 h\), compare through \(F_b\).
The full normalized kernel at \(RS\) is bounded by a constant
times the one at \(Rb\) since \(S\ge b\). The cost against
\(F_b\) is \(O(P_{Rb}+h)\), and the change to \(Y_S\) costs
at most \(C(\sqrt{hV_*}+p|S-b|)\) by the ray formula. This
suffices by Young. Otherwise both widths are near thirds.
Use the adjusted arcs for the pair \(R,b\), paying \(O(P_{Rb})\)
to replace the first indicators, as in UQ1. Their endpoints
differ from those of \(I\) by at most
\(C(\sqrt{hP_{Rb}}+\sqrt{hV_*})\), by UQ1 and comparison in
\(L^1\) on the common slice \(b\). Against the arcs of \(Y_S\)
the extra shifts are \(O(p|S-b|)\). For angular lags \(l\)
near zero each scalar symmetric difference is the sum of the
two absolute endpoint differences after the lag. The scalar cut
has factor \(1/2\). Integrating \(|l+v|-|l|\) over a symmetric
window costs at most \(k(0)v^2\) by evenness and the peak bound.
Lags outside a fixed neighborhood cost exponentially little.
This proves the upper bound. The second moment of \(S-b\) on
crossings is \(O(h^3)\) by the preceding domination, proving (12).

For later use the same domination and (4) show
\[
 \iint_{R<b\le S}m(F_S,F_b)d\omega=o(ht).
\]
Indeed on the row in (10) the mean is \(O(V_*+\sqrt{hV_*})\)
including floor failures. Extend the exterior by \(F_b\) below
\(b\), then use (5) and (8). Comparing to the positive mass of
the constant extension gives
\[
 \int_{S\ge b}m(F_S,F_b)d\mu(S)
       \lesssim_{b_0}\sqrt{P_b/h}+o(t).                       \tag{13}
\]
Here (8) before rounding to \(B_b\) costs
\(O(P_b+\sqrt{hP_b})+o(B_b)\) by (7).

## UQ5. The sharp exterior price

Set
\[
 I_b=\int_b^\infty e^{-R^2/2}\frac{dR}{R^2},\qquad
 C_0=\sqrt{2\pi}/3,\quad K_0=C_0 k_0^2=\frac{3}{4\pi\sqrt{2\pi}},
 \qquad F=e^{-b^2/2}z_I+\int_0^b z\,d\mu .
\]
Then
\[
 \begin{split}
 \iint_{R,S\ge b}(D_A-D_T)d\omega
      &\ge P_b-o(B),\qquad P_b\ge C_0 h|F|^2/I_b-o(B),\\
 \iint_{R,S\ge b}(D_Y-D_T)d\omega
      &\le K_0 h p^2 I_b+o(B).                              \tag{14}
 \end{split}
\]
The first assertion follows from (2) and (7).

Here is a dual proof of the second, retaining the actual pair
cost even for large jumps. Take a smooth cutoff \(\psi\) equal
to one up to \(M\), zero beyond \(2M\), between zero and one,
with \(|\psi'|\le C/M\). Set \(f(R)=e^{-R^2/2}\psi(R)\).
Restrict to \(S=R+hy,\ 0<y<L_0\) for fixed \(L_0\),
and \(b\le R\le2M\). On this compact window the radial density
in \(dR\,dy\) is uniformly
\((1+o(1))R e^{-R^2/2}\phi(y)\) by the Bessel asymptotic,
where \(\phi\) is the standard normal density.
For a bounded label vector \(\lambda\), price the increment
\(z(R)-z(R+hy)\) at
\[
                  l=t\lambda\,y\,\psi(R)/R .
\]
On pairs with all fractions at least \(1/6\),
\[
 P_{RS}\ge l\cdot(z(R)-z(R+hy))
        -(1+o(1))h|l|^2/(4 C_0 R).
\]
Indeed if the price beats the cost and the increment is nonzero,
UQ1 forces its norm divided by \(s\) to be \(O(t)\).
Now (3) and \(\rho_a\sim h/(\sqrt{2\pi}R)\) give the bound
by completing the square. For other fractions the same proof
with an absolute constant instead of the sharp one suffices,
since their measure on this window tends to zero by \(d\to0\).
Use the uniform density comparison on **nonnegative** \(P\)
before applying the price.

For \(0\le y\le L_0\) the linear integral is given by
\[
 \int_b^\infty f(R)(z(R)-z(R+hy))dR
   =hy\left[e^{-b^2/2}z_I+\int_b^\infty f'(R)z(R)dR\right]+o(ht).
\]
Translate the second integral, use (11) in the boundary interval,
and bound the Taylor error by \(O_{M,b_0,L_0}(h^2 d)\)
on the compact window, using (11) also for the omitted boundary
part of the derivative integral. By balance and (9) the bracket
is \(F\) up to an error with limsup in units of \(t\) bounded
by \(C/M\). Including the reverse order, dividing by \(ht^2\),
and sending \(M,L_0\) to infinity gives
\[
 P_b/(ht^2)\ \ge\ \lambda\cdot F/t
            -|\lambda|^2 I_b/(4C_0)-o(1),
\]
in the sense of nonnegative limiting lower difference. We used
\(2\int_0^\infty y^2\phi(y)dy=1\). This is uniform for bounded
\(\lambda\), so use \(\lambda=2C_0 F/(t I_b)\), bounded by
(11) and \(\int |z|d\mu\lesssim d\).

For the last assertion of (14), on \(R,S\ge b\) the differences
of the three ray positions of \(Y\) are
\[
 \frac{\arcsin(n_i\cdot q/R)-\arcsin(n_i\cdot q/S)}{2\pi}.
\]
The same symmetric-lag bound as in UQ4 gives excess at most
\[
 (1+o(1))\frac{3p^2}{8\pi^2\rho_a}(1/R-1/S)^2+O(e^{-c a}).
\]
Using \(S=|(rR+hU,hV)|\) and dominated convergence,
the integral of \((1/R-1/S)^2/\rho_a\) over the exterior square
equals \(\sqrt{2\pi}h(I_b+o(1))\). Indeed
\(|R-S|/h\le hR+|(U,V)|\), both denominators stay above
\(b_0\), and the limiting squared step is \(U^2\).
One can pass to convergent subsequences of the cuts. This proves
(14).

## UQ6. The compact comparison and the balance margin

Let \(M_c\) be the ordinary area of disagreement of \(A,Y\)
inside radius \(b\). We have
\[
 N(U)-N(Y)\ge c_2 h M_c^2/b^3-C h p M_c                     \tag{15}
\]
with absolute constants for sufficiently small \(b_0\).
To verify this take \(e=\sqrt{2(1-r)}\) and center unit-noise
coordinates at \(q\). The compact change has radius
\(Q=(b+p)/e\) and area \(M_c/e^2\). The ordered cut has
factor \(e^2 e^{-p^2/(1+r)}/(\pi(1+r))\) and midpoint weight
\[
 W(z)=\exp[-(e^2|z|^2+2e q\cdot z)/(1+r)] .
\]
At zero linear tilt the [matched tangential comparison (1)](THREE_CELL_MATCHED_TANGENTIAL_WEIGHTS.md)
gives at least .35 of the unweighted cut \(J\), since
\((b+p)^2/(1+r)<10^{-9}\) by choice of \(b_0\).
The difference of the two weights has supremum \(O(p)\)
and Lipschitz constant \(O(ep)\), by the globally bounded
Gaussian derivatives in physical coordinates. Adding a constant
\(O(p)\) and applying [EP2](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md)
bounds its contribution below by \(-O(p)J-O(ep)M_c/e^2\).
Apply [QJA2 (1)](THREE_CELL_JUNCTION_AREA.md) to the remaining
positive multiple of \(J\), proving (15).

For the translated tripod itself,
\[
                 N(Y)-N(T)=-\left(\frac3{8\pi}+o(1)\right)hp^2 .
                                                                  \tag{16}
\]
Indeed the midpoint differentiation in
[MP1](THREE_CELL_NEAR_ONE_PRICED_MOVING_POSE_PINNING.md)
gives zero gradient, isotropic Hessian
\(-N(T)/a_0^2+\mathbb E[|M|^2 1_{\rm cut}]/(2a_0^4)\)
for disagreement, \(a_0^2=(1+r)/2\), and third derivative
\(O(h)\). Both \(N(T)/h\) and the displayed second moment
divided by \(h\) tend to \(3/(2\pi)\). For fixed standardized
step \(Z\), each ray contributes a crossing strip of width
\(e|n_i\cdot Z|\) on its forward half-line, up to a region of
area \(O(e^2|Z|^2)\) near the vertex. Integrate the midpoint
density with weights \(1,|M|^2\). Both limiting half-line
integrals are \(\phi(0)/2\), and
\(\mathbb E|n_i\cdot Z|=2\phi(0)\). This proves (16).

Compare \(A\) first to \(U\) and then to \(Y\). The inner square
cancels in the first comparison. By (12), (14)–(16), for
\(\theta=b^2\) we obtain
\[
 \frac{N(A)-N(T)}h\ge
 c_2 M_c^2/b^3-CpM_c-\frac3{8\pi}p^2
 +\theta P_b/h+(1-\theta)C_0|F|^2/I_b
 -K_0 p^2 I_b-o(t^2).                                        \tag{17}
\]
The mass integral in \(F\) has norm at most \(C(M_c+bp)\),
since a translation changes the three sectors only in strips
of width \(p\). Hence by (11) and \(I_b\asymp1/b\),
\[
 (1-b^2)C_0|F|^2/I_b
 \ge K_0 p^2 e^{-b^2}/(b^2 I_b)-C(p M_c+b p^2)-o(t^2).
\]
The leading cost \(K_0p^2/b\) cancels. In fact integration by
parts gives \(I_b=e^{-b^2/2}/b-\int_b^\infty e^{-R^2/2}dR\),
so
\[
 K_0\left(\frac{e^{-b^2}}{b^2 I_b}-I_b\right)-\frac3{8\pi}
          =2K_0\sqrt{\pi/2}-\frac3{8\pi}+O(b)
          =\frac3{8\pi}+O(b).
\]
All constants outside little-oh errors here are absolute.
Pay \(CpM_c\) with half the area term and \(O(b^3)p^2\).
Choose \(b_0>0\) sufficiently small once and for all, then
take the sequence limit. By (6), (17) forces
\[
                  M_c+p+\sqrt{P_b/h}=o(t).
\]
Inside \(b\) the mismatch with the centered \(T'\) costs
\(O(M_c+bp)\). Outside use (13), the fit error \(o(t)\) and
the boundary shift \(O(p/b)\). Thus \(d=o(t)\), contradicting
\(t^2=d^2+P_b/h\). This proves (1).

## UQ7. Removing the distance condition near one

If the global conclusion failed arbitrarily near one, there
would be a sequence \(h\to0\) with \(d>0\) and
\(N(A)-N(T)\le o(hd^2)\). The compactness and sharp liminf
argument [P2](THREE_CELL_NEAR_ONE.md) for varying planar
partitions applies since \(N(A)/h\) is bounded above by
\(3/(2\pi)+o(1)\). A subsequential limit has balance and
Gaussian perimeter no greater than the tripod. The Gaussian
multi-bubble uniqueness theorem for three cells in two dimensions
forces a regular tripod, whence \(d\to0\), contrary to (1).

This is a planar stability estimate. Passing an optimizer to
two dimensions suffices for an optimal value statement but does
not by itself give a dimension-independent distance estimate.
No explicit new unrestricted correlation endpoint is asserted.
