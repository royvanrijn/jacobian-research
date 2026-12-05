# A centered-entry obstruction and a global displacement test

Put \(h=\sqrt{1-r^2}\). There is a smooth one-parameter family
of ordinary balanced planar partitions \(A_\delta\), \(\delta\ge0\),
with \(A_0=T\), and constants \(c,C>0\), such that for all sufficiently
small \(\delta\) and all \(r\) sufficiently close to one,
\[
  c h\delta^2\le S_r(T)-S_r(A_\delta)\le C h\delta^2.         \tag{DJ1}
\]
In a fixed physical disk the partition is exactly a regular
tripod translated by distance \(\delta\). It agrees with the
original simplex outside a fixed larger disk. Its Gaussian
label distance to \(T\) is \(O(\delta)\).

For every choice \(h\ll\delta(h)\to0\), the innermost circles
of \(A_{\delta(h)}\), in the centered noise coordinate, are
pure out to a radius tending to infinity. In particular
the family violates the first presence step in
[(LP5)](THREE_CELL_LABEL_PRESENCE_PRESSURE.md), even though the
local Euclidean Gaussian-cut fit is an exact translated
minimizer away from the remote repair regions.
Thus coarse closeness, near-optimality, and pose-relative
local compact replacement bounds do not alone force entry into
the centered radial comparison. The family has a strictly positive
Gaussian deficit.

The same construction gives a global test for actual maximizers.
They cannot satisfy a certain directional-disagreement
approximation to \(A_\delta\) at accuracy \(o(\delta)\).
This test is formulated below without regularity assumptions on
the actual maximizer.

## An exactly balanced displaced tripod

Let \(u_1,u_2,u_3\) be the three unit ray tangents of \(T\),
in cyclic order, let \(J\) be the positive quarter turn, and let
\(v=u_3\). Take a smooth radial cutoff \(\chi\) which is one
on \(B_{1/2}\), vanishes outside \(B_3\), and lies in \([0,1]\).
On rays 1 and 2 choose disjoint balls around interior points at
distance one, avoiding every other ray and the origin. Choose
nonnegative smooth functions \(\xi_1,\xi_2\) supported in those
balls and positive on a segment of their respective rays.
Set
\[
  \varphi_{\delta,b}(x)
       =x+\delta\chi(x)v
                 +b_1\xi_1(x)J u_1+b_2\xi_2(x)J u_2 .
\]
For small parameters this is a global smooth diffeomorphism,
as its perturbation of the identity is compactly supported
with Lipschitz norm less than one. The Gaussian cell masses
of its image of \(T\) are smooth in the parameters, by change
of variables. At zero their derivatives in \(b_1,b_2\) are
nonzero multiples of the two label edge vectors of rays 1
and 2. They span the centered label plane. The inverse function
theorem gives smooth \(b=b(\delta)\) with \(b(0)=0\),
\(|b(\delta)|=O(\delta)\), such that
\(A_\delta=\varphi_{\delta,b(\delta)}(T)\) is exactly balanced.
Write \(\varphi_\delta\) for this diffeomorphism.

In a neighborhood of the origin this is the translated
tripod \(T+\delta v\). The origin is at distance
\(\sqrt3\delta/2\) from the nearest translated ray, since
\(-v\) bisects the sector between the other two rays.
The centered noise coordinate \(x=|X|/(\sqrt2 h)\) is
therefore pure up to \(\sqrt3\delta/(2\sqrt2 h)\).
A point changing labels must lie within \(O(\delta)\)
of a supporting line of \(T\); this follows by applying
the uniformly \(O(\delta)\) displaced inverse map.
The Gaussian measure of these strips is \(O(\delta)\).

The Euclidean Gaussian-cut comparison for the translated
tripod applies to every compact replacement, at every
kernel length, by translation and scaling.
[Euclidean tripod calibration](EUCLIDEAN_THREE_CELL_JUNCTION.md)
For compact changes of area \(m\) in a disk strictly inside
the region of exact translation, the distant difference
between \(A_\delta\) and the whole shifted tripod changes
this signed replacement gain by at most
\(4m\exp(-a^2/(2\ell^2))\). Here \(\ell\) is the Euclidean
Gaussian kernel length and \(a>0\) is the distance from the
replacement region to where the two configurations may
differ. The quadratic expansion involves that distant
difference only in its cross term, and the two-dimensional
Gaussian radial tail at \(a/\ell\) gives the bound.
Any normalization of the cut multiplies both sides by
the same normalizing factor.

## Second variation of the Gaussian perimeter

Write \(\Gamma_{e,\delta}(s)=\varphi_\delta(su_e)\),
\(s\ge0\), and decompose its first velocity at zero as
\(\alpha_e(s)u_e+f_e(s)Ju_e\).
Let \(f_{e,\delta}\) denote the normal velocity along the
moving curve, using the normal \(J\) times the unit
tangent pointing away from the apex. Ray 3 stays on its
own supporting ray and has identically zero normal velocity.
At every parameter, differentiating the three masses shows
that the three integrated Gaussian normal fluxes are
equal, since the incoming and outgoing fluxes of each
cell cancel. Ray 3 therefore makes all fluxes zero.
In particular
\[
   \int_0^\infty f_e(s)g(s)\,ds=0,\qquad
                   g(s)=(2\pi)^{-1}e^{-s^2/2}.
\]
All three first velocities are compactly supported in
\(s\), and near the apex equal \(v\).

Let \(P_\gamma\) count interface perimeter once per pair.
Differentiating its integral along each ray twice gives
\[
  P_\gamma''(A_\delta)\big|_{\delta=0}
      =\sum_e\int_0^\infty
                    \bigl(f'_e(s)^2-f_e(s)^2\bigr)g(s)\,ds.
                                                               \tag{DJ2}
\]
For verification, let \(\beta_e(s)\) be the tangential
component of the second velocity at zero.
Along each ray the other second derivative terms,
after multiplication by \(g\), are
\[
 \bigl[g\beta_e\bigr]'
              -\bigl[s g\alpha_e^2\bigr]'.
\]
This follows by differentiating the Gaussian density
and the curve speed separately. The boundary terms
vanish at infinity by compact support, and at zero
since the apex moves linearly and the other term has
a factor of \(s\). The first derivative of the total
perimeter also vanishes, since its boundary term is
\(-g(0)v\cdot\sum_e u_e=0\).
The mean-zero functions \(f_e\) have even extensions
to the Gaussian line. Its first nonconstant even
Hermite degree is two, so each integral of \((f_e')^2\)
is at least twice that of \(f_e^2\). These functions
are nonzero near zero on rays 1 and 2. Hence (DJ2)
is strictly positive.

## Uniformly differentiated noise disagreement

Let \(N_r(A)=1-S_r(A)\), and let
\(m=(X+Y)/2,\ u=(Y-X)/h\). For a correlated standard
Gaussian pair, \(m,u\) are independent with covariances
\((1+r)I/2\) and \(2I/(1+r)\), respectively.
Let \(C_h(m,u)\) be the indicator that
\(m\pm hu/2\) have different labels in \(T\).
In \(N_r(A_\delta)\), pull the joint density back by
\(\varphi_\delta\) on both coordinates. In these variables
the result is
\[
    N_r(A_\delta)=\iint C_h(m,u) F_{r,\delta}(m,u)\,dm\,du,
\]
where \(F_{r,\delta}\) is the product Gaussian density
at the transformed midpoint and transformed normalized
difference, multiplied by the two spatial Jacobians.
For \(\delta\) in a fixed small compact interval, the
density and its first two parameter derivatives have
the common bound
\[
     C(1+|m|^4+|u|^4)e^{-c(|m|^2+|u|^2)}.
\]
Indeed the midpoint displacement and its derivatives
are bounded. The transformed difference has length
comparable to \(|u|\) by bi-Lipschitzness, and its
parameter derivatives have size \(O(|u|)\) by the
uniform spatial Lipschitz bounds on the parameter
derivatives of \(\varphi_\delta\). Differentiating the
Gaussian exponent and Jacobians gives the assertion.

If \(C_h=1\) then \(m\) is within \(h|u|/2\) of one
of the supporting lines of \(T\). Integrating the
common bound over this union of strips gives a constant
times \(h\) after the \(u\) integration. In particular
the second derivative of \(N_r(A_\delta)\) is \(O(h)\)
uniformly.

There is also a sharp limit, including the first two
parameter derivatives:
\[
    h^{-1}N_r(A_\delta)\ \longrightarrow\
       \sqrt{2/\pi}\,P_\gamma(A_\delta)
         \quad\text{in }C^2\text{ of a small parameter interval}.
                                                               \tag{DJ3}
\]
Here is a direct proof. At fixed \(u\), the segment crosses
ray \(e\) on the set of midpoints \(m=su_e-\alpha h u\),
\(s\ge0\), \(-1/2\le\alpha\le1/2\). This parametrization
has Jacobian \(h|u\cdot Ju_e|\). If two distinct rays are
crossed, the two crossing positions are at angle
\(120^\circ\), and their magnitudes are each at most
the segment length \(h|u|\). Thus the overlap sets lie
in a disk of radius \(3h|u|/2\) and contribute \(o(h)\)
at fixed \(u\). Outside their union with this multiplicity
the disagreement event agrees with single-ray crossing.
The common strip bound permits dominated convergence
for this calculation in the \(u\) variable and for
the first two parameter derivatives. The convergence
is uniform in the parameter by smoothness on compact
sets and the common tails.

At \(r=1\) the pulled-back density in the limit is
\[
 \phi_2(\varphi_\delta(m))\,
 \phi_2(D\varphi_\delta(m)u)
                  \bigl(\det D\varphi_\delta(m)\bigr)^2 .
\]
Integrating it against \(|u\cdot Ju_e|\) and changing
variables in \(u\) produces
\(\sqrt{2/\pi}\,\phi_2(\varphi_\delta(m))
 |D\varphi_\delta(m)u_e|\).
This is the weighted curve speed in (DJ3). The
same domination justifies differentiation of this
limiting formula.

For every fixed \(r\), the first derivative of the
noise stability at \(\delta=0\) vanishes. The shape
derivative is the sum of the three interface integrals
of velocity times the adjacent score difference.
Those score differences vanish on the rays by the
label-swapping reflection. Equivalently differentiate
the two smooth Gaussian pairings separately at the
boundaries. Now (DJ2) and (DJ3) give a fixed positive
lower bound on \(h^{-1}\partial_\delta^2 N_r(A_\delta)\)
in a small parameter interval for all sufficiently high
\(r\). The upper bound above and integration in \(\delta\)
prove (DJ1), and also
\(\partial_\delta N_r(A_\delta)\ge c h\delta\).

## A global test for actual maximizers

The same curve of partitions is generated by a smooth,
compactly supported, Gaussian-measure-preserving velocity
field \(V_\delta\) depending smoothly on \(\delta\). One
explicit construction in the plane uses
\(V_\delta=\phi_2^{-1}J\nabla\psi_\delta\).
Prescribe \(\psi_\delta\) on each oriented interface to be
the integral, from the apex along the interface, of its
Gaussian density times the normal velocity. The three
integrals vanish beyond the perturbed segments by the
zero-flux observation, so the traces have compact support.
Near the apex \(p=\delta v\), the prescriptions coincide
with the smooth function
\[
 (v\cdot J(x-p))\int_0^1\phi_2(p+t(x-p))\,dt .
\]
Indeed along \(x=p+su_e\) its derivative in \(s\)
is \((v\cdot Ju_e)\phi_2(p+su_e)\).
Away from that neighborhood, extend the remaining smooth
traces by cutoffs in disjoint compact tubular collars
along the moving interfaces. The curves are small
smooth perturbations of distinct rays there, so they
have such collars with smoothly varying coordinates.
The resulting field has zero Gaussian divergence,
and its normal traces and apex velocity agree with
the specified movement. Its time-dependent flow
therefore sends the cells along \(A_\delta\), using
tangential reparametrization along each interface.

For any measurable partition \(A\), the derivative of
\(N_r\) along the frozen field \(V_\delta\) exists by
pullback of the joint density, even when \(A\) has no
perimeter bound. For the two partition comparisons let
\(C_h^A(m,u)\) indicate different labels at \(m\pm hu/2\),
and define
\[
 {\cal D}_r(A,B)=h^{-1}\iint
    (1+|m|^4+|u|^4)e^{-c(|m|^2+|u|^2)}
               |C_h^A(m,u)-C_h^B(m,u)|\,dm\,du ,
\]
where \(c>0\) is small enough for the common pullback
bound. The difference between the two derivatives
along \(V_\delta\) is bounded by
\(C h\,{\cal D}_r(A,B)\), using the same joint-density
derivative estimate. If \(A\) is an actual balanced
maximizer, its derivative along \(V_\delta\) vanishes,
because the field preserves Gaussian measure in both
directions. The derivative for \(A_\delta\) along
the same field is \(\partial_\delta N_r(A_\delta)\).
Consequently every actual maximizer satisfies
\[
                       {\cal D}_r(A,A_\delta)\ge c'\delta
                   \quad(\delta>0) .                        \tag{DJ4}
\]
The constants are independent of \(r\) sufficiently close
to one and of small \(\delta\). This identifies a global
quantity that can distinguish the displaced mode. Applying
it to arbitrary maximizers would require a comparison to
their actual exterior repairs, or sufficiently accurate
directional-disagreement control relative to a balanced
model of their geometry. Pose-relative fitting only in a
local window does not give that accuracy.

## A fixed signed test for the normalized disagreement measure

For a fixed smooth compactly supported Gaussian-preserving field
\(V\), let \(H_{r,V}\) be the derivative of the log pair density
under the simultaneous pullback, including the two Jacobians.
Write \(a=(1+r)/2\), \(b=2/(1+r)\), and \(x_\pm=m\pm hu/2\).
In the midpoint coordinates used above,
\[
 \begin{split}
 H_{r,V}(m,u)={}&\operatorname{div}V(x_-)+\operatorname{div}V(x_+)\\
 &-\frac{m}{a}\cdot\frac{V(x_-)+V(x_+)}2
   -\frac{u}{b}\cdot\frac{V(x_+)-V(x_-)}h .
 \end{split}
\]
Put
\[
 d\mu_r^A=h^{-1} C_h^A(m,u)\phi_{aI_2}(m)\phi_{bI_2}(u)\,dm\,du,
 \qquad
 H_{1,V}(m,u)=\operatorname{div} V(m)-u^{\mathsf T}DV(m)u ,
\]
Here \(\phi_{aI_2},\phi_{bI_2}\) denote the planar densities with the
indicated covariance matrices. The limit formula uses
\(\operatorname{div}V(m)=m\cdot V(m)\). Define the directional
perimeter measure of the smooth model by
\[
 d\mu_0^{A_\delta}(m,u)=
       \phi_2(m)\phi_2(u)|u\cdot\nu(m)|\,
       d\mathscr H^1_{\Sigma(A_\delta)}(m)\,du .
\]

There is one fixed field \(V=V_0\) from the balanced displacement
at zero, independent of \(r,\delta\), and constants \(c_0,C_0>0\)
for which every actual maximizing partition \(A\) satisfies
\[
 \int H_{r,V}\,d(\mu_r^{A_\delta}-\mu_r^A)\ \ge\ c_0\delta ,
 \qquad
 \int H_{1,V}\,d(\mu_0^{A_\delta}-\mu_r^A)\ \ge\ c_0\delta-C_0h
                                                               \tag{DJ5}
\]
for small positive \(\delta\) and \(r\) sufficiently close to one.
Consequently the displacement can be tested using a signed smooth
probe, with no requirement that thickness-\(h\) disagreement strips
of the two partitions overlap.

To prove this, write \(F_r(\delta,V)=\int H_{r,V}\,d\mu_r^{A_\delta}\).
For every Gaussian-preserving \(V\), \(F_r(0,V)=0\) by stationarity
of the simplex. Uniformly for \(r\) near one,
\[
 |F_r(\delta,V)-F_r(0,V)|\le C|\delta|\|V\|_{C^3}.
\]
Indeed, pull back \(F_r\) by the same \(\varphi_\delta\) used in
(DJ3). The derivative acts on the pair density and on \(H_{r,V}\)
at the transformed coordinates. The first derivatives of \(H_{r,V}\)
grow at most quadratically in \((m,u)\) with constant
\(C\|V\|_{C^3}\). This follows by writing the last difference quotient
as an integral of \(DV(m+t h u)u\), \(-1/2\le t\le 1/2\).
The differentiated variables and density have the same polynomial
Gaussian domination as in (DJ3). The strip estimate supplies the
factor \(h\) needed for \(h^{-1}\). Apply this with \(V_\delta-V_0\),
whose \(C^3\) norm is \(O(\delta)\) on a common compact support.
The difference \(F_r(\delta,V_\delta)-F_r(\delta,V_0)\) is
\(O(\delta^2)\). The positive derivative of \(h^{-1}N_r(A_\delta)\)
along \(V_\delta\) now gives \(F_r(\delta,V_0)\ge c_0\delta\)
after reducing the parameter interval. On an actual maximizer
the derivative along the same \(V_0\) vanishes. This proves the
first inequality of (DJ5).

For the second inequality, the symmetric two-point expansion
of \(H_{r,V}\) at \(m\) gives
\[
 |H_{r,V}(m,u)-H_{1,V}(m,u)|
    \le Ch^2(1+|m|^2+|u|^4).
\]
Use \(1-r=O(h^2)\), the centered differences of the two evaluations
and the \(C^3\) bounds on \(V\). Integrating this error against
\(\mu_r^A\) costs at most \(Ch\) for any partition by
\(C_h^A\le1\) and the uniform Gaussian moments. On the smooth
model, the replacement of \(\mu_r^{A_\delta}\) by
\(\mu_0^{A_\delta}\) against \(H_{1,V}\) also costs at most \(Ch\),
uniformly in small \(\delta\). For verification, use again the
ray-crossing coordinates of (DJ3). The multiple-crossing disk
contributes \(O(h^2|u|^2)\) before normalization. On the
single-ray integrals the pulled-back midpoint moves from
\(\varphi_\delta(su_e)\) by \(O(h|u|)\). The normalized chord
differs from \(D\varphi_\delta(su_e)u\) by \(O(h|u|^2)\),
using the uniform bounds on its first and second spatial
derivatives. The density, the two Jacobians and the test
function in these integrals therefore change by at most
\(Ch\) times a fixed polynomial Gaussian majorant; it is
integrable in \(s,u\) after multiplication by \(|u\cdot Ju_e|\).
This comparison can first be made on \(h|u|\le1\); the complementary
integrals are exponentially small using the uniform lower
bi-Lipschitz bound, and the same is true of the limiting integral.
The resulting limit after the chord change of variables is
precisely \(\int H_{1,V}\,d\mu_0^{A_\delta}\).
Combining the two errors with the first inequality proves (DJ5).


## A local two-point test in which prices cancel

For \(r\ge 9/10\), suppose a stationary configuration \(A\) is fitted to a
regular tripod \(Y_p\) with apex \(p\) on \(B_R(p)\), and let
\[
 |(A\ne Y_p)\cap B_R(p)|\le \varepsilon h^2,\qquad
 |(1-r)p/h|\le1/100,\qquad R\ge3h .
\]
Choose a ray of \(Y_p\) with tangent \(\tau\) and pair normal \(n\)
satisfying \(|p\cdot n|\ge |p|/\sqrt2\); the three pair normals give
this by their frame identity. If the two corresponding adjusted
scores tie within distance \(\sigma h\) of each of the physical
points \(x_0=p\) and \(x_1=p+(2h/r)\tau\), then
\[
          |p|\le\frac{80}{h}
           \left(\sigma+\frac{\varepsilon}{\pi}
                    +2\exp[-(R/h-3)^2/2]\right).                   \tag{DJ6}
\]
The two tie points must be for the same pair. In particular an exact
translated tripod on a fitted disk with \(R\gg h\sqrt{\log(1/h)}\)
has a quantitatively pinned apex if \(A\) is stationary. For an
approximate fit, the useful errors are relative to \(h|p|\).

Indeed, set \(w=(1-r)p/h\), and use noise coordinates with
\(\tau=(1,0)\), \(n=(0,1)\) oriented into the upper of the paired
labels. Let \(P\) be the convolution with the standard planar
Gaussian of the upper indicator minus the lower indicator for
the centered tripod. By reflection \(P(\ell\tau)=0\), with
tangential gradient zero. The normal derivative at \(\ell\tau\) is
\[
 a(\ell)=\phi(0)\left[2\Phi(\ell)
                  +e^{-3\ell^2/8}\Phi(-\ell/2)\right].
\]
The distributional normal derivative has weight \(2\) on the
positive horizontal ray and \(1/2\) on each of the other rays.
Their Gaussian integrals at \(\ell\tau\) are respectively
\(\phi(0)\Phi(\ell)\) and
\(\phi(0)e^{-3\ell^2/8}\Phi(-\ell/2)\), proving the formula.
In particular \(a(2)-a(0)>.3\phi(0)>.1\).
The directional Hessian is bounded in absolute value by
\(\mathbb E|Z^2-1|\le2\) for standard normal \(Z\), by differentiating
the kernel against a function bounded in absolute value by one.
At the two Gaussian observations the tripod's smoothed pair
scores are \(P(-w)\) and \(P(2\tau-w)\). Taylor expansion at
\(0,2\tau\) shows their difference has magnitude at least
\(.1|w|/\sqrt2-2|w|^2\ge |w|/20\).

At each observation, the Gaussian density on the fit error inside
the disk is at most \((2\pi h^2)^{-1}\). The conditional means lie
within \(3h\) of \(p\), so the outside contribution is at most
\(2\exp[-(R/h-3)^2/2]\), using the planar Gaussian radial tail.
Thus either pair score differs from the model there by at most
\(\varepsilon/\pi+2\exp[-(R/h-3)^2/2]\).
The actual pair score is \(r/h\)-Lipschitz by the differentiated
Gaussian formula. Because both nearby ties use the same price
difference, the difference between the two actual pair scores
is at most \(2\sigma\). Use \( |w|=(1-r)|p|/h\) and
\(h/(1-r)=(1+r)/h\le2/h\) to obtain (DJ6).
