# Local Hardy control of equal-width exterior sectors

Let \(9/10\le r<1\), \(h=\sqrt{1-r^2}\), and \(0<q_0\le10^{-3}\).
Consider an ordinary balanced planar Gaussian partition. Suppose that
on almost every circle outside \(B_{q_0h}\) it consists of three arcs
of width \(2\pi/3\), one per label. Both the common rotation and the
cyclic order of the labels can vary arbitrarily with radius.
The partition on \(B_{q_0h}\) may be arbitrary.
Then the regular simplex has greater noise stability unless the
partition is a rotated or relabelled simplex up to null sets.

The proof bounds the central interaction in terms of actual
differences of neighboring poses. A logarithmic trial shows why a
fixed lower envelope for the angular kernel fails to give even the
corresponding uniform common-mode probe estimate.

## Pairwise loss for arbitrary rotations and label orders

Rescale \(R=hx\). Represent a circular assignment by its position
\(g(x)\), specified by the center angle of label 1 and one of the
two cyclic orders. These data are measurable: the first angular
Fourier coefficient of each arc gives its center, with fixed
nonzero magnitude.

Set \(a=2\pi/3\), \(F_\kappa(\theta)=e^{\kappa\cos\theta}\).
For two assignments with the same cyclic order and relative
rotation \(v\), their angular agreement against this kernel is
\[
     P_\kappa(v)=\frac{3}{(2\pi)^2}
        \int_{-a}^{a}(a-|t|)F_\kappa(v+t)\,dt .
\]
This follows by integrating the difference between two uniform
positions in the corresponding arcs. The function is even,
periodic, and decreasing on \(0\le v\le\pi\).
Indeed the triangular weight is an integral of indicators of
intervals \([-s,s]\), \(0\le s\le a\). The derivative of the
corresponding kernel integral is \(F_\kappa(v+s)-F_\kappa(v-s)\le0\),
as \(\cos(v+s)-\cos(v-s)=-2\sin v\sin s\).
When \(\kappa>0\), the decrease is strict on the open half-circle.

Two assignments of opposite cyclic orders instead give the
angular average of \(P_\kappa(v)\) over \(v\). In fact their
three relative label shifts are \(v,v+2\pi/3,v-2\pi/3\).
For a fixed arc on the first circle the three corresponding
arcs tile the second circle. Their summed contribution equals
the average of the three contributions with the same relative
shift. Consequently the opposite-order deficit from \(P_\kappa(0)\)
is at least \((1-1/(2\pi))(P_\kappa(0)-P_\kappa(1/2))\).

Use the metric \(v(x,y)\) equal to the circular distance
between the center angles, capped at \(1/2\), for the same
cyclic order, and equal to \(1/2\) for opposite orders. The
capped circular distance is a metric on each order, and the
constant cross-order distance satisfies the triangle inequality.
Thus for all poses their angular deficit is at least
\((4/5)(P_\kappa(0)-P_\kappa(v(x,y)))\).
For \(0\le v\le1/2\), twice integrating the second derivative
of the triangular formula gives
\[
 P_\kappa(0)-P_\kappa(v)
 =\frac{6}{(2\pi)^2}v^2\int_0^1(1-\tau)
   \left[F_\kappa(\tau v)
     -\tfrac12\{F_\kappa(a+\tau v)+F_\kappa(a-\tau v)\}\right]d\tau .
\]
Let \(E\) be the integral of the right-hand side without the
coefficient \(6/(2\pi)^2\), with
\(\kappa=rxy\), against
\(xy e^{-(x^2+y^2)/2}dx\,dy\) on \([q_0,\infty)^2\).
The exterior-exterior stability loss relative to any single
fixed pose is at least \((3/25)h^2E\), by the scaled planar
joint Gaussian and \(6/(2\pi)^2>3/20\).

## A rotation and order determined at the noise scale

Write \(\mathbb E_\eta\) for the uniform average over
\(\eta\in I_2=[1,3/2]\), and use \(g(\eta)\) as the reference
pose at every radius. Let \(D_\eta(x)\) be the fraction of the
circle with different labels from that reference. If the poses
have the same order and relative angle at most \(1/2\), then
\(D_\eta(x)\le3v(x,\eta)/(2\pi)\), by the three shifted
boundaries. Otherwise \(D_\eta(x)\le1=2v(x,\eta)\).
Thus \(D_\eta(x)\le2v(x,\eta)\) for all cases. With
\[
 H(x)=e^{r q_0x}-1+\tfrac12 r^2 q_0^2,\qquad
 X_\eta=\int_{q_0}^\infty H(x)x e^{-x^2/2}D_\eta(x)\,dx ,
\]
we will choose one reference for which
\[
                           X_\eta\le1100 q_0\sqrt E.          \tag{CH1}
\]

In the kernel defining \(E\), \(\cos(\tau v)\ge7/8\)
whereas \(\cos(a\pm\tau v)\le0\). The bracket is therefore
strictly positive and at least \((7/8)\kappa\) for all positive
\(x,y\). If \(x,y\ge1\), it also exceeds one half of
\(e^{\kappa\cos(\tau v)}\), since \(e^{(7/8)(9/10)}>2\).
For \(q_0\le x\le1\) and \(1\le y\le3/2\), integration in
\(\tau\) shows that the kernel of \(E\) before \(v^2\) is
at least \(x^2/16\). Hence
\[
       \mathbb E_\eta\int_{q_0}^1 x^2v(x,\eta)^2dx\le32 E .
\]
Since \(H(x)\le q_0(x+1)e^{q_0x}\), Cauchy–Schwarz bounds the
mean contribution to \(X_\eta\) from this interval by
\(36q_0\sqrt E\), including the factor two from \(D_\eta\).

For larger radii use \(I_j=[j/2,(j+1)/2)\), \(j\ge2\), and
\[
 \Psi_j(z)=\min(j^2z^2,jz),\qquad
 \lambda_j=e^{-(1-r)((j+2)/2)^2}.
\]
On \(I_j\times I_{j+1}\) the energy density is at least
\(\lambda_j\Psi_j(v)/90\). Indeed the same-ray exponential
obeys
\[
 \int_0^1(1-\tau)e^{\kappa\cos(\tau v)}d\tau
   \ge (3/20)e^\kappa\min(1,1/(\sqrt{\kappa}v)).
\]
This follows by restricting to
\([0,\min(1/2,1/(\sqrt{\kappa}v))]\) and using
\(\cos z\ge1-z^2/2\). The remaining Gaussian factor is at
least \(e^{-1/2}\lambda_j\), since \(|x-y|\le1\). With
\(xy\ge j^2/4\) and \(xy/\sqrt{\kappa}\ge j/2\), the bound
follows from \(3e^{-1/2}/160>1/90\).

For a chain from \(I_2\) to \(I_J\), write \(G\) for the
sum of increments at most \(1/j\), and \(B\) for the sum
of the larger ones. The weighted Cauchy inequality gives
\(G^2\le\sum_{\rm small}\Psi_j\), since
\(\sum_{j=2}^\infty j^{-2}\le1\). Also
\(B\le\sum_{\rm large}\Psi_j\). The end-to-end metric
is bounded both by \(G+B\) and by \(1/2\), so its square
is at most \(2G^2+B\), and in particular at most
\(4\sum\Psi_j\). Average every vertex independently
uniformly on its cell. Each pair integral has normalization
four, and the last interval \(I_J\) has length \(1/2\).
For \(J\ge3\) this gives
\[
 \mathbb E_\eta\int_{I_J}v(x,\eta)^2dx
 \le 8\sum_{j=2}^{J-1}\iint_{I_j\times I_{j+1}}\Psi_j(v)
 \le720e^{(1-r)((J+1)/2)^2} E .
\]
For \(J=2\) the same density bound on \(I_2^2\) applies
with \(\Psi_2(v)=4v^2\) and interval normalization two for
the anchor. This also gives the displayed upper bound.
Thus
\(\mathbb E_\eta\int_{I_J}v(x,\eta)dx
 \le20 e^{(1-r)((J+1)/2)^2/2}\sqrt E\).

For \(s=J/2\) and \(x\in I_J\), one has \(s\le x\le1.5s\).
Combining \(1-r\le .1\), \(q_0\le .001\), and the bound on
\(H\), the mean contribution to \(X_\eta\) on this cell is
at most \(150q_0 s^2 e^{-3s^2/8}\sqrt E\). The sum of
\(s^2e^{-3s^2/8}\) at these half-integers is less than seven,
by twice its integral on \([0,\infty)\) plus twice its
maximum, respectively less than four and two.
The total mean is less than \(1086q_0\sqrt E\).
This gives a reference pose satisfying (CH1). If \(E=0\),
the strictly positive kernel makes the pose constant
almost everywhere, and any such constant pose gives \(X_\eta=0\).

## Absorb the arbitrary central assignment

Write \(T\) for the simplex in the chosen reference pose,
\(q=(1_A-1_T)1_{B_{q_0h}}\), and
\(m=\gamma_2((A\ne T)\cap B_{q_0h})\).
Equal exterior arc masses and exact balance give
\(\int q\,d\gamma_2=0\) in all three labels.

On the core, each supporting-line normal derivative of
the reference pair contrast is at least \(1/(2h)\).
Its value at zero is \(3r/(2\sqrt{2\pi}h)\), and its
Hessian norm bound \(r^2/h^2\) changes that derivative
by at most \(q_0/h\). The Gaussian strip estimate of
(PH3) yields the linear regret
\(2L_{\rm in}>m^2/(4q_0h^2)\) when \(m>0\), and zero
when \(m=0\). Also the change in the exterior interaction
with the fixed reference center is nonpositive. For any
two labels, the two reference central sectors are reflections
in their pair line. At each point of the correct reference
sector their score difference for this restricted source
has the correct sign by the positive odd kernel on the
corresponding half-plane. This holds regardless of how
many exterior labels moved across their reference rays.

The quadratic center term is at most \(6q_0^2m^2/h^2\).
The constant kernel part \(1/h^2\) vanishes by balance and
the kernel deviation on the central square is at most
\((e^{2q_0^2}-1)/h^2<3q_0^2/h^2\). The product of the
norms of the vector indicator differences on the mismatch
product is at most two. The center–exterior mixed term,
frozen at zero in its central argument, likewise vanishes.
The remaining kernel deviation gives the bound \(4mX_\eta\)
as in (PH4), now with the true angular mismatch fraction
\(D_\eta\) on each circle. By (CH1) and Young's inequality,
\[
 4mX_\eta
 \le4400q_0m\sqrt E
 \le \frac1{20}h^2E+96800000 q_0^2\,m^2/h^2.
\]
The cost is absorbed by the exterior coefficient \(3/25\)
and the central reserve, since
\((96800000+6)q_0^2<1/(4q_0)\) for \(q_0\le10^{-3}\).
Thus equality forces \(E=m=0\), giving the same labelled
simplex at every radius, including the center.

## A no-go for the fixed clipping envelope

Let the PH2 angle spread be any fixed \(W>0\) with \(W\le1/2\).
Write the scaled fixed-envelope kernels \(A_r(x,y)\) and
\(B_r(x,y)\) on \(x,y\ge q_0\), without radial differential
factors. Extend the defining upper integrand for \(A_r\)
to all \(\tau\ge0\). It follows that
\[
        0\le A_r-B_r\le A_r
              \le C_W\sqrt{xy}e^{-(x-y)^2/2}.
\]
Here the extra Gaussian factor \(e^{-(1-r)xy}\) was bounded
by one. This is the loss of one power of radius in the
fixed envelope.

Set \(L=1/h\), \(u_L(x)=(1-\log_+x/\log L)_+\), and subtract
its full ordinary radial Gaussian mean in physical
coordinates. This gauge correction is \(O(1/\log L)\):
on \(h<R<1\) the function is \(-\log R/\log L\),
and on \(0<R\le h\) it is bounded by one.
Its Dirichlet energy with \(A_r-B_r\), in the physical
normalization, is \(O(h^2/\log L)\). For a proof use
\(y=x+z\ge x\). If the difference is nonzero then \(x<L\).
For \(1\le x<L\),
\[
 |u_L(y)-u_L(x)|\le \frac{z}{x\log L},\qquad
 \sqrt{x(x+z)}\le x(1+z/2).
\]
The \(x\)-integral is \(O(1/\log L)\), and the Gaussian
\(z\)-integral is bounded. For \(x\le1\), use
\(|u_L(y)-u_L(x)|\le z/\log L\), giving
\(O(1/\log^2 L)\). The constant gauge shift has no effect
on these energies. Multiplying the trial by any fixed small
positive angle keeps it in the allowed angular spread.

For each fixed scaled \(x\), the gauge-corrected value
converges to its nonzero interior height as \(h\) tends
to zero. Any fixed nonnegative nonzero integrable probe
with compact support at the noise scale consequently
keeps a nonzero response. The actual absolute probe weight
in (PH4) also has a nonzero limit, since \(H(x)\) does so
for fixed \(q_0>0\) and \(x>q_0\). Thus no uniformly bounded
constant controls the natural \(h^2\)-scaled square of the
central probe by this fixed-envelope energy, even in the
common sector with the full ordinary-mean rotation gauge.
The obstruction concerns the relaxed kernel and the
associated uniform probe bound. It is absent from the
exact mixed comparison proved above.

The theorem requires equal exterior widths. The bound
does not control the centered label-plane modes of an
unequal-width polar chart, and it does not construct
polar charts for actual maximizers.

[Exact polar Hessian and center coupling](THREE_CELL_POLAR_INTERFACE_COMPARISON.md)
· [Nonlinear annular comparison](THREE_CELL_HIGH_POLAR_COMPARISON.md)
