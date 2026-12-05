# Finite tagged-arm entry from adjusted scores

Let \(A\) be an actual balanced planar three-cell Gaussian noise
stability maximizer. Write \(V_i=T_r1_{A_i}-\beta_i\), and give
the centered label plane \(\mathbf1^\perp\subset\mathbb R^3\)
the orientation in which its three pure label directions
\(w_i=e_i-\mathbf1/3\) are cyclic in order \(1,2,3\).
Put \(G=V-\mathbf1/3\), using centered prices so that \(\sum_i V_i=1\).

## A circle degree test supplies all three finite tagged arcs

Fix \(R>0\). Suppose there are three points \(x_i\) on the circle
of radius \(R\), in the positive cyclic order, where label \(i\)
wins strictly. On the positively oriented boundary arc from
\(x_i\) to \(x_{i+1}\) assume the third label \(k\) is a strict
loser, meaning \(V_k<\max(V_i,V_{i+1})\) throughout.
No assumption on the number of pair ties in the boundary arcs
is required. Suppose every triple tie in \(B_R\) is a
positive-Jacobian zero of \(G\). Then the disk has exactly one
triple tie \(p\). All three incident tags have regular embedded
arcs from \(p\) up to the boundary, of arclength at least \(R-|p|\)
each. Additional interfaces away from these three arcs are allowed.

In fact the boundary map \(G/|G|\) lies on each indicated arc
in the complement of the third label's closed winning sector.
That complement is one open angular arc of length \(4\pi/3\).
Only the two allowed labels' winning sectors occur there.
Along the boundary from a point where \(i\) wins to one
where \(i+1\) wins, the directions therefore have a lift in
this fixed interval. Homotope the three endpoint directions
within their pure winning sectors to \(w_i/|w_i|\).
On each intervening arc, homotope the lift to the short
positive sector-center interpolation with those endpoints.
This computes boundary degree one. There are finitely many
zeros in the closed disk, since every zero is nonsingular and
no zero lies on the boundary. All have degree \(+1\), proving
uniqueness. An independent certification of degree one on
the boundary can replace the three phase and spectator tests.

Near \(p\) the two score differences are analytic coordinates,
so each tag has exactly one genuine incident germ. At a
regular interface point where the third score is strictly
lower, the fitted pair zero curve continues as an actual
interface, since its gradient is nonzero and the third score
remains below the tied score. An arc of that pair cannot
terminate at a vanishing pair gradient by (G20). In the
interior the only other possible endpoints of the regular
component would be triple ties, by the local finite analytic
stratification. The arc cannot return to \(p\) because
there is only one germ of its tag. Compactness and the
finite local stratification therefore continue the arc to the
circle. The length bound follows from its displacement.
[Regular pair edges and genuine triple junctions (G20)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

In particular this criterion supplies the finite arcs needed by
(OA6)–(OA9) if \(R-|p|\) meets the finite-length requirement and
\(|p|\) meets the displacement requirement. On a certified rate
band the same score conditions give the same geometric conclusion
at each rate where they hold.
[Finite-arm surface comparison](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#arcs-close-to-the-origin-and-endpoint-implications)

## Conditions on the orientation and the junction location

At a triple tie it suffices to have each cyclic pair gradient
point within angle strictly less than \(\pi/6\) of its ordered
simplex normal, where the normal is in the direction in which
the ordered reference contrast increases. The angle between
the first two corresponding gradients then lies strictly
between \(60^\circ\) and \(180^\circ\) in the positive ordered
sense. Their determinant has the same sign as the simplex
determinant, and hence is the positive degree orientation.

Alternatively, suppose any triple tie is already known to be
in \(B_a\) with \(a<R\). Write \(h=\sqrt{1-r^2}\),
\(D_0=DG(0)\), and let \(s_0\) be the smaller singular value of
\(D_0:\mathbb R^2\to\mathbf1^\perp\). For all unit \(u,v\) and all
\(x\), differentiation of the exact Gaussian conditional law gives
\[
 \left|D^2G(x)[u,v]\right|\le K_r,
 \qquad K_r=\frac{2r^2}{\sqrt3h^2}.
\]
Indeed the centered label code has constant norm \(\sqrt{2/3}\),
and the second derivative probe
\((u\cdot Z)(v\cdot Z)-u\cdot v\), \(Z\sim N(0,I_2)\),
has squared mean \(1+(u\cdot v)^2\le2\). The derivative
prefactor is \(r^2/h^2\). If \(D_0\) has positive determinant
and \(s_0>K_ra\), then the whole disk \(B_a\) has positive score
orientation, by the bound
\(\|DG(x)-D_0\|\le K_r|x|\) and the straight matrix interpolation.
The unique triple \(p\) also satisfies
\[
 |p|\le\frac{|G(0)|}{s_0-K_ra/2}.
\]
This follows from \(G(p)=0\), the lower singular value at zero,
and the Taylor error \(K_r|p|^2/2\). In particular one can test
junction orientation and location using central smoothed-score
values and gradients, together with the absence of triple ties
on the remaining annulus. The gradient test needs no chart
and the annular test need only compare score values.

## A position-only angular score test

Fix \(r\in[.90,.91]\) and take orthonormal coordinates \(u,n\)
along one reference ray and toward its upper label \(j\),
with lower label \(i\) and spectator \(k\). Write a receiver
as \(x=su+tn\), and its conditional source as \(Y=rx+hZ\).
Suppose the source on the guard
\(\{|Y\cdot u-rs|\le(13/4)h\}\) has pure upper label \(j\)
for \(Y\cdot n>h/4\) and pure lower label \(i\) for
\(Y\cdot n<-h/4\). Inside the strip and outside the
longitudinal guard all labels may occur. At each receiver
with these source properties and \(|t|\le h/4\) one has
\[
 \partial_{n/4\pm u}(V_j-V_i)(x)>.007\,r/h,\qquad
                  T_r1_{A_k}(x)<.201.
\]
Thus the spectator cannot win, by the uniform winner floor
\(41/150\) used in (SX0). When the source test holds throughout
a longitudinal interval and the two lateral receiver labels
bracket the strip, it supplies one pair interface in the
strip, a graph of slope at most \(1/4\). No derivative or
normal hypothesis at an incoming cut is needed. The
assertion about the graph describes only the indicated strip;
any exclusion of competitors outside it uses the appropriate
separate receiver phase test.
[Winner floor and exterior propagation (SX0)](THREE_CELL_EXTERIOR_FINITE_ANNULUS.md#first-longitudinal-occurrence-in-a-confined-exterior)

To verify the derivative, set \(\mu=rt/h\),
\(I=[-1/4-\mu,1/4-\mu]\), and write \(z_n=Z\cdot n\) and
\(z_u=Z\cdot u\). First treat the pure source condition outside
\(I\) as global longitudinally, modifying only the arbitrary
part beyond the guard back to those pure labels. The
normalized score derivative is the conditional integral of
\((z_n/4\pm z_u)(1_{A_j}-1_{A_i})(Y)\).
The known contribution for \(z_n\notin I\) is
\((\phi(1/4-\mu)+\phi(1/4+\mu))/4\), since the longitudinal
Gaussian has mean zero. The unknown contribution for \(z_n\in I\)
is bounded below by
\(-(\int_I|z|\phi(z)\,dz)/4-2\phi(0)\mathbb P(Z_n\in I)\).
The sum of the two arguments \(1/4\pm\mu\) is \(1/2\),
and both are in \([0,1/2]\). Concavity of \(\phi\) and
monotonicity of \(z\phi(z)\) on that interval give
\[
 \phi(1/4-\mu)+\phi(1/4+\mu)\ge\phi(0)+\phi(1/2),\qquad
 \int_I |z|\phi(z)\,dz\le\phi(0)-\phi(1/2).
\]
Also \(\mathbb P(Z_n\in I)\le\phi(0)/2\).
The resulting lower bound is \(\phi(1/2)/2-1/(2\pi)\).
Restoring the original source beyond the longitudinal guard
costs at most \(2\mathbb E[(|z_u|+|z_n|/4)1_{\{|z_u|>13/4\}}]\)
from the normalized derivative. By independence and the
standard normal first tail moment, this is
\(4\phi(13/4)+2\phi(0)\overline\Phi(13/4)\).
The derivative inequality now follows, for example from
\(\phi(1/2)>.35\), \(\phi(13/4)<.00204\),
\(\phi(0)<.4\), \(\pi>3.14\), and the Mills bound
\(\overline\Phi(13/4)<.00204/(13/4)\).
The same strip and guard bounds put the spectator score below
\(\phi(0)/2+2\overline\Phi(13/4)<.2013\).
Using \(\phi(0)<.399\) in this last estimate puts it below \(.201\).
The derivative inequality is uniform across the entire
receiver strip; summing the two directions gives strict
normal increase and comparing them gives the graph slope
bound by implicit differentiation.

The finite-arm test requires score entry on the boundary and
control of all triple-tie orientations inside it. The strip
comparison can supply binary boundary portions from coarse
pure-source regions and does not itself establish those
regions. These are sufficient geometric conditions on
actual candidate scores, not an unconditional correlation
interval or a classification of their full exterior.


## Annular parity gives separate starting points without orientation tests

Suppose \(0<a<R\), all genuine triple junctions in the disk
of radius \(R\) lie in the closed disk \(\overline B_a\), and the adjusted score map
on its outer circle avoids zero and has odd winding.
Then each tag has an embedded regular arc from radius at
most \(a\) to radius \(R\), possibly with different inner
starting points. In particular these arcs have arclength
at least \(R-a\). It suffices to have the three phase and
spectator boundary conditions above to obtain winding one.
No condition on the number, valence, or orientation of
central junctions is needed for this separate-start version.

To see this, first use transverse inner and outer cuts in
the triple-free annulus. One can choose circles with radii
arbitrarily close to \(a\) from above and \(R\) from below.
The critical radii of the restriction of \(|x|\) to each
local regular pair arc have measure zero, and there are
finitely many local strata in the compact annulus. The
outer winding is stable for cuts sufficiently close to \(R\)
because \(G\ne0\) on the original outer circle.

The active \(i/j\) tie directions in the centered label
plane form one ray. At a transverse outer crossing of
this ray there is a regular \(i/j\) interface crossing of
the chosen outer cut. The number of these crossings is odd
because its signed count is the winding number. A regular
pair arc in the annulus cannot terminate at a vanishing
pair gradient by (G20). It also cannot terminate at a tie
of the third label that is dormant in the sense that the
third strict winner set is absent from a neighborhood:
the local regular pair level curve then still separates
the two actual winners. If the third winner accumulated
there, it would be a genuine triple, excluded in the
annulus. Thus tagged arcs, extended through every dormant
tie, can only end at a cut or close. Outer-to-outer arcs
consume two outer crossings each. The odd crossing count
for each tag forces at least one inner-to-outer arc of that
tag.

For the original radii take a sequence of nested transverse
guards converging to the two circles. Local finiteness of
the restricted analytic arc network on the closed annulus,
including continuations through dormant ties, gives a
subsequence of chosen arcs on the same pair component.
That component connects the two limiting radii. Its endpoint
at the inner circle may itself be a triple, which causes
no problem for the length bound. Equivalently, one can use
the strict inequalities in the OA8 finite-arm criterion and
retain sufficiently close transverse guards, with no passage
to the limiting cuts. The separate-start route uses the
first-order displacement allowance (OA8); the unique
common-junction criterion above supplies the quadratic
allowance (OA9).

## A numerical entry condition for the surface comparison

On \([.90,.91]\), let \(a\) bound the distances of the three starting
points from the origin and \(L\) be a common length up to the
outer cut. Let \(K_r^{T}(s,t)\) denote the arclength density of
(OA2) on the reference tripod, summing over all the arm pairs.
With \(d=1-r^2\), this is \(6K_{\mathrm{same}}+3K_{\mathrm{cross}}\),
where
\[
 K_{\mathrm{same}}=\frac{e^{-(s^2+t^2-2rst)/(2d)}}{4\pi^2d},
 \qquad
 K_{\mathrm{cross}}=\frac{e^{-(s^2+t^2+rst)/(2d)}}{4\pi^2d}.
\]
Translating the selected arm coordinates by their respective
starting points changes the kernel exponent in (OA3) by at
most \((a(s+t)+a^2)/(1-r)\) in absolute value: the shift terms
have absolute sum at most \(2(1+r)(a(s+t)+a^2)\) in the
numerator. Thus the centered arclength comparison on the translated
arms supplies
\[
 \mathcal J_r(A)\ \ge\
 \int_{[0,L]^2} e^{-(a(s+t)+a^2)/(1-r)}K_r^{T}(s,t)\,ds\,dt.
 \tag{FE1}
\]
This test involves only a two-variable Gaussian integral at the
actual rate and the two geometric parameters. If a separate-start
test uses strict inequalities, the same test applies with a
slightly increased \(a\) and decreased \(L\) at transverse cuts.

For a simple uniform bound use
\(K_r^{T}(s,t)\le(9/(4\pi^2d))e^{-(s^2+t^2)/(2(1+r))}\).
The mass of this upper density on the quadrant is at most \(4\)
and its \(s+t\) moment is at most \(9\). The portion outside
\([0,L]^2\) is at most \(8e^{-L^2/4}\), using
\(2\overline\Phi(x)\le e^{-x^2/2}\) for \(x\ge0\). Since
\(1-e^{-u}\le u\) for \(u\ge0\), (FE1) implies
\[
 S'_r(T)-\mathcal J_r(A)
 \ \le\ 100a+45a^2+8e^{-L^2/4}.
\]
Consequently any right contact satisfying the finite tagged-arm
conditions and
\[
 100a+45a^2+8e^{-L^2/4}
       <\frac{1-r}{r}\mathcal E_r(A)
 \tag{FE2}
\]
is impossible by (OA6). For a common nondegenerate junction one
can instead use the quadratic displacement bound (OA9), or the
weighted arm test (OA11) when its hypothesis holds. The score
degree and parity tests reduce geometry entry to the specified
bounded disk and annulus. A bound for those score tests and the
relative loss in (FE2) on arbitrary contacts is still needed.

The signed annular test also supplies a sharper finite-arm
comparison. On a triple-free annulus, every nonzero outer score
winding gives three throughgoing tags with consistently oriented
crossings. The inner trace may have other crossings. Short
prefixes of the unselected arcs pay their signed flux in the
surface comparison. On \([.90,.91]\) the resulting loss is at
most \(410a^2+5e^{-L^2/4}\) for inner radius \(a\le .04\) and
available radial span at least \(L\ge2\).
[Quadratic finite-arm comparison (FP4)](THREE_CELL_FINITE_PORT_FLUX_CANCELLATION.md)
