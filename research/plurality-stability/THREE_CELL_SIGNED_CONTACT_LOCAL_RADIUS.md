# An explicit local radius for the three-quarter signed comparison

Let \(T\) be the regular three-sector simplex in the plane and \(A\)
an ordinary balanced partition. Align the first moments by choosing
\(T\) to maximize its centroid inner product with \(A\). Write \(B_*\)
and \(B_A\) for the labeled centroid matrices and set
\[
 R_1=\|B_*\|_F^2-\operatorname{tr}(B_*^{\mathsf T}B_A).
\]
At \(r=3/4\) and \(\eta=1/3\), the signed degree-two test satisfies
\[
       F_{3/4,1/3}(A;T)>0
       \qquad\text{if}\qquad 0<R_1\le 2^{-362}.                \tag{SLR1}
\]
In particular a box whose aligned regret is bounded above by
\(2^{-362}\) can contain no nonsimplex right-contact maximizer.
The cutoff is conservative. Its proof uses the directed
\(4/5\) weighted interface bound from (SC4), with explicit errors
for the finite Hermite head.
[Signed score and directed interface calculation, SC1–SC4](THREE_CELL_SIGNED_CONTACT_TEST.md#a-directed-degree-two-gap-at-three-quarters)

## Bounds for the normal projection

Let \(K=T_r-\frac13r\partial_rT_r\), let \(e_i=1_{A_i}-1_{T_i}\),
and put \(s^2=L_K(A;T)\). For each directed transfer \(i\to j\)
write \(h_{ij}=1_{T_i\cap A_j}\).
In its orthonormal pair coordinates \(t,z\), the first coordinate
\(t\ge0\) is signed distance toward \(T_i\) from the pair line, and
\(z\) uses the outward ray tangent. The source sector imposes
\(z\ge-t/\sqrt3\). On that sector put
\(G= T_r(1_{T_i}-1_{T_j})\).
The ordinary pair formula (CT2), at \(u=r/\sqrt{1-r^2}>1\),
gives
\[
  \frac{\Phi(2ut)-1/2}{2}\ \le\ G\ \le\ 2\Phi(ut)-1 .
\]
For the lower bound retain the portion \(v\ge ut\) in (CT2),
where its \(\Phi\) factor is at least \(1/2\). The upper bound
follows by replacing that factor with one. By symmetry and
Chebyshev, \(\Phi(2)-1/2\ge3/8\). The lower bound is increasing
and concave in \(t\ge0\), so \(G\ge(3/16)\min(t,1)\).
The score comparison (SC2) and the nonnegative correlation
derivative (CT3) therefore give
\[
 \frac{\min(t,1)}{128}\le K(1_{T_i}-1_{T_j})(x)\le 2t,
 \qquad x\in T_i.                                             \tag{SLR2}
\]
Here \(3/(16\cdot21)>1/128\) and \(2\phi(0)u<2\).
Consequently
\(\sum_{i\ne j}\int \min(t,1)h_{ij}\,d\gamma_2\le128s^2\).
The aligned regret is
\(R_1=\ell\sum_{i\ne j}\int t h_{ij}\,d\gamma_2\):
each transfer incurs the linear gap
\((b_i^*-b_j^*)\cdot x=\ell t\), where \(b_i^*,b_j^*\)
are the reference centroids and \(\ell=\sqrt{9/(8\pi)}>1/2\)
is their pairwise distance. It follows that \(s^2\le4R_1\).
If \(R_1>0\), the lower bound gives \(s>0\).
[Exact aligned first-moment regret](THREE_CELL_HERMITE_SEPARATION.md#a-common-cutoff-for-the-local-and-global-tests) ·
[Ordinary pair scores, CT2–CT3](THREE_CELL_CORRELATION_CONTACT.md#pointwise-score-growth)

Choose \(H=2^{-100}\), and from each \(h_{ij}\) retain only
\(|x|\le64,\ 0\le t\le H,\ z\ge0\). Project onto the ray
\(t=0,\ z\ge0\), with the projected mass divided by \(s\).
Write \(\phi\) for the standard scalar Gaussian density and
\(d\nu=\phi(0)\phi(z)\,dz\) for the ray measure. For each
directed transfer let \(m(z)=\int_0^\infty h_{ij}(t,z)\phi(t)\,dt\)
before these restrictions. For fixed \(z\),
\[
 \int_0^\infty \min(t,1)h_{ij}(t,z)\phi(t)\,dt\ge \frac12m(z)^2 .
\]
In fact the layer-cake integral up to \(m(z)\le1/2\) of the
mass beyond distance \(a\) is at least
\(\int_0^{m(z)}(m(z)-a)\,da\), since \(\phi(t)\le1\).
Thus \(\int m^2\phi\le256s^2\) and the full directed transfer
has Gaussian mass at most \(16s\).

For every normalized Hermite polynomial \(P\) of degree at most two,
and for the tangential coordinate function \(P(t,z)=z\), the change
between the original normalized moment and the retained projected
moment has absolute value at most
\[
 \varepsilon=2^{-42}\qquad\text{when}\qquad s\le2^{-180}.       \tag{SLR3}
\]
Use \(|P(x)|\le 1+|x|^2\).
On \(|x|>64,\ t\ge1\), Cauchy–Schwarz bounds the error after division
by \(s\) by
\(\sqrt{128}\sqrt{\int_{|x|>64}(1+|x|^2)^2\,d\gamma_2}\).
Here \(h_{ij}\le1\) and its mass where \(t\ge1\) is at most \(128s^2\).
On \(|x|>64,\ t<1\), use \(|z|>32\) and the bound on
\(\int m^2\phi\) to obtain the error
\(16\sqrt{\int_{|z|>32}(2+z^2)^2\phi(z)\,dz}\).
The two integrals are at most \(82e^{-1024}\) and \(35e^{-256}\),
respectively. This follows by splitting their Gaussian
exponents and integrating the polynomial against variance two.
The total exterior error is less than \(2^{-120}\).

Inside \(|x|\le64\), discarding \(t>H\) costs at most
\(2^{20}s/H\), by (SLR2). The remaining part with \(z<0\)
has \(|z|\le H\), where \(|P|\le3\). Its cost is at most
\(48\sqrt H\), by Cauchy–Schwarz against \(m\).
Moving a retained point to the ray changes its polynomial value
by at most \(128H\), since the normal derivative of each such
polynomial on the ball has absolute value at most \(128\).
The normalized transfer mass bound gives a projection error at
most \(2^{12}H\). Adding the four errors proves (SLR3).

## A weighted energy bound on the projected flux

Orient the three pairs cyclically, with
\(d_{ij}=\mathbf e_i-\mathbf e_j\) in the label coordinates for
the oriented pair \((i,j)\). The positive and negative directed
projected densities on each ray have the form
\(m_{ij}^{\mathrm{ret}}/(s\phi(0))\) and
\(m_{ji}^{\mathrm{ret}}/(s\phi(0))\), where \(m^{\mathrm{ret}}\)
is the conditional normal mass after the restrictions. Define the
signed speed \(f_{ij}\) by taking \(j\to i\) minus \(i\to j\),
so that \(d_{ij} f_{ij}\,d\nu\) is its vector of projected label
transfers. Write \(\|f\|_{a_K}^2=\sum_{ij}\int a_K f_{ij}^2\,d\nu\)
on the three oriented rays. The bounds on \(a_K\) are
\[
                         1/32<a_K\le 2 .
\]
The lower bound follows from (SC3), which gives \(9/250\).
For the upper bound, take the right normal derivative of (SLR2)
on the ray, where the modified score gap vanishes.

On the ball of radius \(64\), the absolute second normal derivative
of the signed pair score is at most \(2^{14}\). To verify this,
write \(U=T_r(1_{T_i}-1_{T_j})\). The OU generator identity gives
\(K(1_{T_i}-1_{T_j})=U-(x\cdot\nabla U-\Delta U)/3\).
Differentiating twice in the unit normal \(n\), the result is
\((\partial_{nn} U-x\cdot\nabla\partial_{nn} U+\Delta\partial_{nn}U)/3\).
Each component derivative of order \(j\le4\) in an orthonormal
basis containing \(n\) is bounded by
\((r/\sqrt{1-r^2})^j\sqrt{j!}<2^j\sqrt{j!}\) for \(j\ge1\), by the conditional
Gaussian derivative formula and \(|1_{T_i}-1_{T_j}|\le1\).
The three terms of the displayed derivative are bounded in
absolute value by \(6\), \(28|x|\), and \(160\), respectively.
This gives the proposed bound on the ball.
[Exact signed ray slope, SC3](THREE_CELL_SIGNED_CONTACT_TEST.md#a-directed-degree-two-gap-at-three-quarters)

Taylor's formula along the retained normal segments now bounds
the pair score below by \(a_K(z)(1-2^{-81})t\).
For a normal density of mass \(m^{\mathrm{ret}}\) bounded
by \(\phi(0)\), its first moment is at least
\((m^{\mathrm{ret}})^2/(2\phi(0))\), again by filling the
lowest normal distances. Subtracting the two nonnegative
densities on each ray can only decrease the sum of their
squares. The total weighted energy therefore satisfies
\[
                      \|f\|_{a_K}^2\le\frac{2}{1-2^{-81}} .   \tag{SLR4}
\]

## Restoring the mass and rotation constraints

Let \(\nu_0=\int_0^\infty d\nu=\phi(0)/2\in(1/8,1/4)\).
The exact label balance says the three cyclic signed
full transfer masses are equal, and (SLR3) bounds the
difference between any two projected signed masses by
\(4\varepsilon\). Make the three projected masses equal
by subtracting from each speed its mass excess over the average
divided by \(\nu_0\).
Each such coefficient has absolute value at most \(32\varepsilon\).
The norm of the change is at most \(96\varepsilon\) using \(a_K\le2\).

The nearest-moment gauge gives zero sum of the signed
tangential moments of the original transfers. Indeed the
infinitesimal rotation condition is
\(\sum_i b_i^*\cdot J(b_i-b_i^*)=0\), where \(J\) rotates
counterclockwise by \(90^\circ\). For the cyclic outward
normal \(J\tau_{ij}\) on ray tangent \(\tau_{ij}\), transferring
\(i\to j\) contributes
\((b_j^*-b_i^*)\cdot Jx=\ell\,\tau_{ij}\cdot x\).
Thus the rotation defect of the projected signed flux is
at most \(6\varepsilon\). The constant correction raises
this bound to at most \(102\varepsilon\), since
\(\int_0^\infty z\,d\nu<1\). Subtract a multiple of the
rotation speed \(z\) on every cyclic ray. This preserves
balance, and the coefficient has absolute value at most
\(102\varepsilon/(3\nu_0)<272\varepsilon\), since
\(\int_0^\infty z^2d\nu=\nu_0\).
Its weighted norm is less than \(544\varepsilon\).
The corrected speed \(g\) consequently satisfies both
constraints of (SC4) with
\[
                        \|g-f\|_{a_K}\le640\varepsilon .
\]

Let \(\mathcal M\) denote the vector of all degree-one and
degree-two labeled Hermite moments of a vector of interface
speeds, with their multipliers' square roots included. Its norm
from \(L^2(a_K\,d\nu)\) is at most \(96\). Indeed \(a_K^{-1}<32\)
and a coordinate polynomial on a ray is bounded by \(1+z^2\).
For each of the 15 entries, Cauchy–Schwarz gives a squared
norm bound \(32\cdot3\cdot6\nu_0<576\). All the multipliers
are at most one. For the normalized true transfer head
\(z(e)/s\), (SLR3) gives
\(\|z(e)/s-\mathcal M(f)\|\le24\varepsilon\).
Apply (SC4) to the corrected speed and use (SLR4) to obtain
\[
 \frac{\|z(e)\|}{s}
 \le \sqrt{\frac45}
       \left(\sqrt{\frac{2}{1-2^{-81}}}+640\varepsilon\right)
       +24\varepsilon+96\cdot640\varepsilon
 < \sqrt2 .
\]
For example, the parenthesis is less than \(10/7\), the
first factor is less than \(9/10\), and the remaining sum
is less than \(1/100\). The resulting bound is strictly
less than \(7/5<\sqrt2\).
Therefore the adverse degree-two energy is less than
\(2s^2=2L_K\). If \(R_1\le2^{-362}\), (SLR2) gives
\(s\le2^{-180}\), so all the estimates apply and prove (SLR1).
