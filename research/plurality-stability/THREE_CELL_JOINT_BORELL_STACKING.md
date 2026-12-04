# Joint Borell dissipation and quantile stacking

Fix \(0<\rho<1\). Let \(f_i=1_{A_i}\) for an ordinary balanced
three-cell Gaussian partition. Write \(P_s=T_{e^{-s}}\),
\(u_i=P_s f_i\), \(v_i=\Phi^{-1}(u_i)\), and \(a_i=\nabla v_i\).
The Gaussian pair \((X,Y)\) has correlation \(\rho\).
Use \(J_r(p,q)=\Phi_{2,r}(\Phi^{-1}p,\Phi^{-1}q)\), and let
\(k_r\) denote the bivariate standard Gaussian density at correlation
\(r\). A prime means evaluation at \(Y\) instead of \(X\).

The summed Borell functional is
\[
 F_s(A)=\mathbb E_\rho\sum_i J_\rho(u_i(X),u_i(Y)).
\]
It starts at \(S_\rho(A)\) and tends to \(3J_\rho(1/3,1/3)\).
For any labels \(i,j\) and \(-1<r<1\), Gaussian integration by parts
gives
\[
 \frac{d}{ds}\mathbb E_\rho J_r(u_i(X),u_j(Y))
  =\mathbb E_\rho k_r(v_i,v_j')
       \big[r(|a_i|^2+|a_j'|^2)-2\rho\,a_i\cdot a_j'\big].
 \tag{BS1}
\]
Indeed \(J_{11}=-r k_r/\phi(v_i)^2\),
\(J_{22}=-r k_r/\phi(v_j')^2\), and
\(J_{12}=k_r/(\phi(v_i)\phi(v_j'))\).
The cross term in integration by parts has coefficient \(\rho\)
because \((X,Y)\) has this covariance. Thus
\[
 F_s'(A)=\rho\,\mathbb E_\rho\sum_i k_\rho(v_i,v_i')
                                      |a_i-a_i'|^2.            \tag{BS2}
\]
This is the sum of the binary identity from
[Mossel and Neeman, Lemma 2.2](https://arxiv.org/pdf/1210.4126).
All probabilities here arise from the same partition.
The quantile gradient satisfies \(|a_i|\le e^{-s}/\sqrt{1-e^{-2s}}\)
by applying the one-dimensional Gaussian centroid bound to the
directional derivative of \(P_s f_i\). Together with bounded
first derivatives of \(J_r\), this permits integration by parts by
Gaussian cutoffs at every \(s>0\). The integrated formula follows
by continuity at the endpoints and monotone convergence in (BS2).

## A late-time comparison fails arbitrarily close to the simplex

Put \(q=\Phi^{-1}(1/3)\), \(I=\phi(q)\), and define
\[
 b_i=\int x f_i\,d\gamma,\qquad
 C_i=\int (xx^\top-\mathrm{Id}) f_i\,d\gamma,\qquad
 B_i=C_i+(q/I)b_i b_i^\top .
\]
Then the exact large-time coefficient is
\[
 \lim_{s\to\infty}e^{4s}F_s'(A)
   =\frac{2\rho(1-\rho)k_\rho(q,q)}{I^2}
                      \sum_i\|B_i\|_{\mathrm F}^2.             \tag{BS3}
\]
To verify it, write \(h=e^{-s}\) and expand the conditional
Gaussian integral at \(h=0\). The second-order expansion is
\(u_i=1/3+h b_i\cdot x+\tfrac12 h^2(x^\top C_i x-\operatorname{tr}C_i)\).
Its differentiated version and \((\Phi^{-1})''(1/3)=q/I^2\) give
\[
 a_i=h b_i/I+h^2 B_i x/I+O(h^3(1+|x|)^C).
\]
These remainders hold on \(|x|\le3\sqrt{s}\) for large \(s\).
Differentiating a shifted Gaussian density three times in \(h\) and
once in \(x\) gives a Gaussian times polynomials bounded in integral
by a polynomial in \(|x|\), since the conditional variance is
bounded away from zero and \(h|x|\le1\) on this region. The inverse
normal derivatives are uniformly bounded there by convergence of
\(u_i\) to \(1/3\). Outside the corresponding radius cutoff for
either \(X\) or \(Y\), apply the quantile gradient bound and boundedness
of \(k_\rho\). After multiplying by \(h^{-4}\), the omitted Gaussian
tails tend to zero. On the cutoff the first slopes cancel in
\(a_i-a_i'\) and the covariance of \(X-Y\) is \(2(1-\rho)\mathrm{Id}\).
This gives (BS3).

There are actual balanced partitions arbitrarily close to the
simplex for which (BS3) is strictly smaller. In the plane, set
\(t=|x|^2/2\) and rotate each circular simplex slice through
\(\epsilon H(t)\), with \(H(t)=t^2-9t/2+3\). Denote the resulting
ordinary partition by \(A_\epsilon\). It has equal widths at
every radius, and \(A_\epsilon\) tends in Gaussian label distance
to the simplex as \(\epsilon\to0\).

For label 1 with center direction \(0\) in the simplex, identify
its centroid with \(B P_1\) in complex coordinates, where
\(B=\sqrt3/(2\sqrt{2\pi})\). Its traceless second moment matrix
has complex coefficient \(c P_2\), where \(c=\sqrt3/(4\pi)\).
Here \(P_1=\mathbb E_{\Gamma(3/2,1)}e^{i\epsilon H}\) and
\(P_2=\mathbb E_{\Gamma(2,1)}e^{2i\epsilon H}\).
The other labels have the respective rotated moments.
These formulas follow by integrating the first and second
angular harmonics of a sector over its width \(2\pi/3\).
Put \(a=-qB^2/I\). Each squared tensor norm in (BS3) is
\[
 2c^2|P_2|^2-2ca\operatorname{Re}(P_2\overline{P_1}^{\,2})
                                   +a^2|P_1|^4 .
\]
The two tilted means of \(H\) vanish, and the respective second
moments \(m_1,m_2\) are \(63/8,33/2\). The coefficient of
\(\epsilon^2\) in the tensor norm is
\[
                  4c(a-2c)m_2+2a(c-a)m_1<0.                  \tag{BS4}
\]
For the last sign use \(-.431<q<-.430\) and \(.363<I<.365\),
which follow from the normal integral, to show \(c<a<2c\).
The moment expansion is justified by \(\mathbb E H^2<\infty\)
under the two tilts. Thus for small nonzero \(\epsilon\) and
each fixed \(\rho\), \(F_s'(A_\epsilon)<F_s'(T)\) at every
sufficiently large \(s\), and \(F_s(A_\epsilon)>F_s(T)\)
there by integrating toward their common endpoint.

On the other hand \(F_0(A_\epsilon)<F_0(T)\) for every small
nonzero \(\epsilon\). At any two nonzero radii, the angular
kernel is \(e^{\kappa\cos\theta}\) with \(\kappa>0\). The
convolution of the kernel with a centered arc is strictly
decreasing in angular distance on \((0,\pi)\), by taking the
difference of its translated endpoint values. Applying the same
derivative test to the convolution with the other arc gives
a unique maximal equal-width pairing at aligned centers.
The twist has a positive-measure collection of radial pairs
with distinct centers. This proves strictness. The simultaneous
label geometry therefore permits a sign reversal on the
pure Borell trajectory and on its integrated terminal tail.
An integrated proof from (BS2) must use earlier time
compensation. The
[two-correlation interpolation](THREE_CELL_BORELL_REVEAL_INTERPOLATION.md)
gives other exact decompositions of the same total deficit. The obstruction does not require independent
choices of the labels, positions or heat histories.

## A finite joint test using a common auxiliary coordinate

For a fixed label order \(i,j,k\), construct an ordinary
partition in \((x,z)\) by assigning the lower interval
\(z\le v_i(x)\) to \(i\), the upper interval \(z\ge-v_k(x)\)
to \(k\), and the intervening interval to \(j\). Use one
Gaussian auxiliary coordinate \(z\), with correlation \(\rho\)
between the two endpoints. The conditional label widths
are \(u_i,u_j,u_k\), so the output is balanced.
Let \(L_s(A)\) be the mean of the three output stability
values obtained by varying the middle label. Expanding the
middle indicator as one minus the lower and upper indicators
gives exactly
\[
 L_s(A)=-\frac13+\frac43F_s(A)
            +\frac13\sum_{i\ne j}\mathbb E_\rho
                         J_{-\rho}(u_i(X),u_j(Y)).             \tag{BS5}
\]
Here the negative scalar correlation describes a lower
threshold at one endpoint and an upper threshold at the
other in the same auxiliary coordinate.
The endpoint values are \(L_0(A)=S_\rho(A)\) and
\(L_\infty(A)=S_\rho(Q)\), where \(Q\) consists of the
three consecutive balanced Gaussian slabs. Applying (BS1),
\[
 L_s'(A)=\frac{\rho}{3}\mathbb E_\rho
  \left[4\sum_i k_\rho(v_i,v_i')|a_i-a_i'|^2
       -\sum_{i\ne j} k_{-\rho}(v_i,v_j')|a_i+a_j'|^2\right].
                                                                  \tag{BS6}
\]
It is a finite integrated inequality for actual global
maximizers that \(\int_0^s L_\tau'(A)\,d\tau<0\) for each
\(s>0\). Within each fixed order, the two outside cells have
disjoint essential closures because the middle probability
is strictly positive at every \(x\). Their adjacency graph
is a path. Dimension reduction makes an actual maximizing
input in dimension at least two also maximize in the lifted
dimension. The common-auxiliary output cannot maximize
there, by the nonbipartite adjacency necessity (FR8).
[The adjacency obstruction for maximizing partitions](FINITE_REFLECTION_TEST_FOR_MAXIMIZERS.md#cross-interface-normals-require-internal-interactions)

A direct active dimension test also applies. If a stack
with outside labels \(i,k\) is invariant in a nonzero
direction \((w,z_0)\), its two threshold graphs satisfy
\(\partial_w v_i=z_0,\ \partial_w v_k=-z_0\) globally.
Here \(w\ne0\). If two orders admit independent base
directions, their common outside probit is affine.
An affine probit of an ordinary smoothed indicator is
a halfspace. Indeed if \(v_i(x)=b+\alpha\cdot x\),
let \(h=e^{-s}\), \(\sigma=\sqrt{1-h^2}\).
If \(|\alpha|<h/\sigma\), the affine sigmoid with parameters
\(\widetilde\alpha=\alpha/\sqrt{h^2-\sigma^2|\alpha|^2}\),
\(\widetilde b=bh/\sqrt{h^2-\sigma^2|\alpha|^2}\)
has this smoothed value. Injectivity contradicts ordinary
labels. At \(|\alpha|=h/\sigma\) the matching halfspace is
the unique input. Larger slopes violate the gradient bound.
If two orders admit parallel base directions, rescale to
make the directions coincide. The two labels other than
their common outside label then have equal slopes in
that direction. A nonzero slope makes both their probabilities
tend to one on the same side, which is impossible. A zero
slope makes all three probits and, by injectivity, the
partition cylindrical. Thus for an input of active dimension
two with no halfspace cells, at least two orders have active
dimension three and cannot tie a global maximizer. For a
fully active planar maximizer the no-halfspace assertion
also follows from the individual cell normal-span restriction
in (AR2).
[Normal-span restriction](GAUSSIAN_MAXIMIZER_ADJACENCY_NORMAL_RANK.md#geometric-exclusions)

## Late stack ordering and a strict competitor for consecutive slabs

The expansion used in (BS3) gives for the fixed order
\(i,j,k\) with middle label \(j\)
\[
 S_\rho(\operatorname{stack}_{s,i,j,k} A)
  = S_\rho(Q)+
      \frac{\rho k_{-\rho}(q,q)}{I^2}|b_j|^2e^{-2s}
      +o(e^{-2s}).                                           \tag{BS7}
\]
The same-label terms have derivative of order \(e^{-4s}\).
The two opposite-threshold terms each have leading derivative
\(-\rho k_{-\rho}(q,q)|b_i+b_k|^2 e^{-2s}/I^2\).
Use \(\sum_i b_i=0\) and integrate to their endpoints.
Averaging yields coefficient
\(\rho k_{-\rho}(q,q)W_1(A)/(3I^2)\),
with \(W_1=\sum_i |b_i|^2\).

For \(A=Q\), an order that reproduces the label intervals
of the original slabs gives the same slab partition after
a rotation, at every \(s\). In fact the two winning
boundaries become the original thresholds for the coordinate
\(h x_1+\sqrt{1-h^2}\,z\). Either order with a noncentral
original slab as middle has \(b_j\ne0\), so (BS7) is
strictly better than \(Q\) at sufficiently large finite
\(s\), for every \(\rho>0\). Thus the averaged response
for input \(Q\) has equal endpoints and is nonmonotone.

Averaging the three choices of middle label is essential
to this late-time comparison. For a fixed middle label
the coefficient in (BS7) is larger for consecutive slabs
with a halfspace as that label than for the simplex,
since \(I(1/3)^2>3/(8\pi)\).
Taking the maximum over the three constant orders has the
same reversal, because all three simplex coefficients agree.

The late stack comparison between an arbitrary fixed
nonsimplex input and the simplex has the desired strict
order, even though the pure Borell trajectory can reverse
that order. In fact the first-moment maximum is strict.
The centered triangle of the \(b_i\) is in a plane,
and its Gaussian support expectation is its perimeter
divided by \(2\sqrt{2\pi}\), by the polar integral.
Each label satisfies \(b_i\cdot x\le\max_j b_j\cdot x\),
so \(W_1(A)\) is at most that support expectation.
The sum of squared side lengths is \(3W_1(A)\).
Cauchy–Schwarz bounds the perimeter by \(3\sqrt{W_1(A)}\).
Equality for positive \(W_1\) requires equilateral vertices
and assignment to the centroid winners, which is the
simplex up to symmetries. Therefore the leading
coefficient in (BS7) after averaging is strictly larger for
the simplex than for each fixed nonsimplex. If a nonsimplex
input had \(S_\rho(A)>S_\rho(T)\), a crossing of the
shared stack trajectories would be necessary. The small
and large time formulae alone give no control of its sign.

## Initial geometric charge

For consecutive slabs or a planar partition with interfaces
composed of finitely many line or ray pieces, (BS6) has a
normal-interaction limit at \(s=0+\). Write \(K_\rho(x,y)\)
for the Gaussian joint density at the original correlation.
For a common interface \(e\), \(n_e\) is the inward normal
of either incident cell, with that choice fixed on \(e\).
For distinct interfaces \(e,f\), use \(n_{e\cap f}\) for the
two inward normals of their common label. All sums over
distinct interfaces below are ordered.
\[
 \begin{split}
 L'_0(A)=\frac{\rho}{3}\Bigg[
   6\sum_e\iint_{e\times e}K_\rho(x,y)|n_e(x)-n_e(y)|^2\,d\sigma_xd\sigma_y\\
   +\sum_{e\ne f}\iint_{e\times f}K_\rho(x,y)
                \{2-6n_{e\cap f}(x)\cdot n_{e\cap f}(y)\}
                                                \,d\sigma_xd\sigma_y
                 \Bigg].                                    \tag{BS8}
 \end{split}
\]
To verify the limit in (BS1), let \(h=e^{-s}\),
\(\sigma=\sqrt{1-h^2}\). On each open face parameterize
\(hx=x_0+\sigma v n_i\) for its label \(i\), and \(hy=y_0+\sigma w n_j\)
on the other face. On compact pieces away from corners,
\(v_i(x)\to v\), \(v_j(y)\to w\),
\(\sigma a_i(x)\to n_i(x_0)\), and
\(\sigma a_j(y)\to n_j(y_0)\). This follows by rescaling the
conditional Gaussian and its first derivative to a halfspace.
The relative Jacobian supplies \(\sigma^2 h^{-2d}\) in
the two slabs and \(\iint k_{\pm\rho}(v,w)\,dv\,dw=1\).
For domination, the probability of the wrong side of a cell
is at most the Gaussian tail at
\(\operatorname{dist}(hx,\partial A_i)/\sigma\).
Thus the bivariate probit weight is at most a constant
times an exponential of minus a positive constant times
the sum of the squared distances to the two boundaries
divided by \(\sigma^2\). The quantile gradient bound supplies
at most \(4h^2/\sigma^2\) for the squared gradient sum or
difference. For each of the finite faces the transverse
Gaussian distance weight integrates to \(O(\sigma)\).
Near a corner in a disk of radius \(\delta\) it integrates
to \(O(\sigma(\delta+\sigma))\). The Gaussian joint density
is bounded above by a product of decaying Gaussians at any
fixed \(\rho\), so tail errors outside a large disk are
uniformly small. First restrict to compact face interiors,
then let the corner disks shrink and outer cutoff grow.
This proves the limiting interaction formula for each
term of (BS6). Its coefficient for the same interface is
\(6|n_e(x)-n_e(y)|^2\). For different interfaces there is
one common label. The three crossed label choices yield
\(2|n-n'|^2+|n+n'|^2\) and the one same-label choice yields
\(|n-n'|^2\), giving the second coefficient in (BS8).

For consecutive slabs, the same-edge terms vanish and
the two middle inward normals on the distinct faces are
opposite, so \(L'_0(Q)>0\).
For the simplex the same-edge terms vanish and the angle
between inward normals of the common sector is \(\pi/3\),
so \(L'_0(T)<0\). The near-zero condition reflects
second variation with one transverse Gaussian direction
and edge orientations induced by the stack order.
The finite inequality (BS6) applies at all positive times
without interface charts.

## Every finite interval coloring admits a strict stack improvement

For a balanced partition of the Gaussian line into finitely many
interval pieces, the averaged stack has \(L'_0(A)>0\).
The conclusion also holds for a locally finite switching set
with at most polynomially many switches in \([-R,R]\) as
\(R\to\infty\).

In one dimension the faces are switch points. Let \(x<y\)
be two distinct switches, \(C(x,y)\) the set of labels incident
to both, and \(n_i(x)\in\{-1,1\}\) the inward normal into
an incident label \(i\). Formula (BS8)'s coefficient for this
pair equals
\[
  \sum_{i\in C(x,y)}(2-6 n_i(x)n_i(y))
               +8\,1_{\{|C(x,y)|=2\}}.                       \tag{BS9}
\]
Indeed different interface types have one shared label, and
repeated types have two with the same signed product.
The same-switch contribution in (BS8) is zero.
Every pair of switch types has at least one common incident
label because there are only three labels.

For each label the normal signs alternate along its ordered
switches. Decompose the joint density of the two scalar
observations through a common Gaussian of variance \(\rho\):
\[
 K_\rho(x,y)=\int\phi_\rho(z)\phi_{1-\rho}(x-z)
                                \phi_{1-\rho}(y-z)\,dz ,
\]
where \(\phi_a\) is the centered scalar density of variance \(a\).
For fixed \(z\), set \(w_x=\phi_{1-\rho}(x-z)\) on that label's
switches. The superlevel sets of \(w_x\) are contiguous blocks
of the ordered switches, so their signed sums have magnitude
at most one. Layer cake gives
\[
 \left|\sum_x n_i(x)w_x\right|\le \sup_x w_x.
\]
It follows from expanding this square that
\(\sum_{x<y} n_i(x)n_i(y)w_xw_y\le0\).
Integrate over the common Gaussian. The signed contribution
in (BS9) therefore has nonnegative total for each label.
There are at least two switches since all three masses are
positive. Hence the constant positive term for their shared
label and strict positivity of \(K_\rho\) give \(L'_0>0\).
The same face limit applies to (BS1) for each fixed order.
Since the mean derivative is positive, one fixed order strictly
improves stability for every sufficiently small \(s>0\).

For polynomially growing switch counts, the terms are absolutely
summable. Here are the details for using (BS8) at infinity.
In the small-time proof, the distance envelope for the
boundary of a label is bounded above by
\(\sum_a \exp(-c|hx-a|^2/\sigma^2)\), where the sum runs over
its switches \(a\). Multiplying by \(e^{-c' x^2}\) and
completing the square gives an integral at most
\(C\sigma\sum_a e^{-c''a^2}<\infty\), uniformly for \(h\) near
one. On \(|x|>R\) split off a factor \(e^{-c'R^2/2}\)
and apply the same bound to \(e^{-c'x^2/2}\).
The analogous bound in the other variable controls the
two-variable truncation after division by \(\sigma^2\).
Inside each compact interval the switches are finite.
This extends the face limit by truncation. For the layer
cake argument every positive superlevel contains only
finitely many switches, and the same Gaussian bound
gives absolute summability and Fubini.
In particular the argument excludes a one-dimensional
globally maximizing cylinder: its analytic winner differences
have at most \(O(R^2)\) zeros on \([-R,R]\) by the Jensen
count in (FR2), so its switches satisfy the tail condition.
[Analytic score and zero-count estimates (FR1–FR2)](FINITE_REFLECTION_TEST_FOR_MAXIMIZERS.md#uniform-gaussian-perimeter-and-a-hermite-tail)

## Conditional stacking preserves each fiber's masses

Write \(x=(u,v)\) with scalar fiber \(v\). In the stack
construction smooth only in \(v\) and leave \(u\) unchanged.
The resulting ordinary lift preserves every conditional
label mass given \(u\). Equations (BS5) and (BS6) still
hold with \(u_i=P_s^v f_i\) and with only the \(v\) derivative
in \(a_i\). Indeed the correlated \(u,u'\) variables are
integrated outside the conditional Gaussian generator in
\(v,v'\). If a label has probability zero or one in a fiber,
the corresponding probability is constant there and its
averaged generator derivative vanishes. The Borell terms
with these fibers are taken by their continuous boundary
extensions.

For the special case of balanced fibers, write
\(b_i(u)=\int v f_i(u,v)\,d\gamma_1(v)\),
\(M=\mathbb E\sum_i b_i(U)^2\) and
\(C=\mathbb E_\rho\sum_i b_i(U)b_i(U')\). Put
\(K_\pm=k_{\pm\rho}(q,q)\) for \(q=\Phi^{-1}(1/3)\).
The conditional stack again tends to the balanced slabs.
Its exact terminal coefficient is
\[
 L_s(A)-S_\rho(Q)
 =\frac{\rho e^{-2s}}{3I^2}
       \big[K_-(2M-C)-4K_+(M-C)\big]+o(e^{-2s}).              \tag{BS10}
\]
The leading conditional gradient is \(e^{-s}b_i(u)/I\)
and is uniform in \(u\) on bounded \(v\) ranges.
The common label sum is zero, so the two squared-gradient
sums in (BS6) have leading coefficients \(2(M-C)\) and
\(4M-2C\). Integrating the derivative gives (BS10).
The usual Gaussian cutoff and the uniform gradient
bound justify the expansion under the integral.

In particular, if all global centroids are orthogonal
to the fiber direction but \(M>0\), then \(C\le\rho M\).
The coefficient in (BS10) is strictly negative. To see it,
use \(K_-/K_+=\exp[-2\rho q^2/(1-\rho^2)]\) and put
\(x=1/(1-\rho)\). Since \(|q|>2/5\),
\[
 \frac{2-\rho}{1-\rho}\frac{K_-}{K_+}
 \le (x+1)e^{-(4/25)(x-1)}
 \le (25/4)e^{-17/25}<4 .
\]
This exactly controls the sign at \(C/M=\rho\);
the coefficient grows with \(C/M\).
Balanced slab fibers with opposite orientations on
the two halves of the \(u\) coordinate realize \(M>0\),
\(\mathbb E b=0\). Thus the favorable terminal ordering
of the full stack need not persist under conditional
stacking. Its finite-spectrum comparison still uses
a single ordinary lifted partition.

## Floating-point screening

The numerical experiment evaluates (BS5) by scrambled
Sobol Gaussian pairs. Slab probabilities are normal
integrals. Simplex probabilities are bivariate normal
integrals. The twisted posterior uses a polar Fourier–Bessel
expansion with Gauss–Legendre radial quadrature.
Bivariate probabilities use Plackett correlation quadrature.
For illustration at \(\rho=.90\), the observed stack for
slab input was about .76271 at \(s=.22\) against the slab
endpoint about .7425. The simplex stack was about .77414
at \(s=.22\). For twist \(\epsilon=.035\), the observed
difference \(F_s(A_\epsilon)-F_s(T)\) at the same rate
was about \(-.00110\) at \(s=.08\) and \(+4.9\cdot10^{-6}\)
at \(s=1\). These evaluations screen the exact formulas
and do not certify new correlation intervals.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_borell_stacking.py

The stack comparison is a nonlocal test on a common endpoint
partition. It leaves open a trajectory inequality that would
exclude an interior crossing with a maximizing input.
