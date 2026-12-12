# A limitation of tests on a single Gaussian rotation

The [rotation slope bounds](THREE_CELL_ROTATION_SLOPE.md) use the
same partition at several angles. How much more would be gained by
imposing consistency at every finite set of angles on the same
circle? Even the following joint requirements on a scalar function
\(S\) do not imply the tripod comparison.

* There is a stationary random measurable three-coloring \(L\) of
  the circle, invariant in law under color permutations, with
  \(\Pr(L(0)=L(u))=S(\cos u)\) at every angle.
* \(S(r)=1/3+\sum_{n\ge1}p_nr^n\) with all \(p_n>0\) and
  \(\sum p_n=2/3\).
* Writing \(T(r)\) for tripod stability, we have \(S<T\) on
  \(0<r\le.91\) and \(.98\le r<1\). The limiting ratio
  \((1-S(r))/(1-T(r))\) at one is strictly greater than one.

In fact these conditions permit \(S(.95)>T(.95)\). This is an
obstruction for scalar tests. No Gaussian partition with this
stability function is supplied. In particular the construction does
not enforce the moment-dependent reserve (1) of the rotation proof
or the maximizing partition's score equations.

## A perturbation of three random arcs

Restrict the tripod to \(X\cos u+Y\sin u\) for independent standard
planar Gaussians. The inverse images of its rays are three rays
almost surely. Their successive arc lengths are strictly less than
\(\pi\). Write the lengths as \(\pi-x,\pi-y,\pi-z\), indexed by the
opposite ray, so \(x+y+z=\pi\), with all three positive. The law of
\((x,y)\) has a density bounded below by
\[
                        C\sin x\sin y\sin z                       \tag{1}
\]
for some \(C>0\) throughout the open triangle.

Indeed let \(M=[X\ Y]\) and take the three unit ray directions
\(v_i\) summing to zero. The vectors \(V_i=\operatorname{adj}(M)v_i\)
also sum to zero. The common possible sign reversal relative to
\(M^{-1}v_i\) leaves the gaps unchanged. The pair \(V_1,V_2\)
is an invertible linear image of the four Gaussian entries, because
the two-dimensional adjugate is an invertible linear operation.
Its density has a positive minimum on the product of disks of
radius two. Take the positive orientation and use polar coordinates
for these two vectors. Their included angle is \(\pi-z=x+y\).
The triangle with directed sides \(V_i\) has opposite angles
\(x,y,z\), so the first two lengths are \(l\sin x,l\sin y\).
The absolute Jacobian from \((l,x,y)\) to the two lengths and
included angle is \(l\sin z\). Multiply by both polar radii,
integrate the common direction and restrict to \(1<l<2\) to get (1).

With a uniform starting angle, the agreement probability at
\(0\le u\le\pi\) for given gaps equals
\[
 \frac{1}{2\pi}\big[(\pi-x-u)_++(\pi-y-u)_++(\pi-z-u)_+\big].       \tag{2}
\]
This follows by intersecting each arc with its translate. Uniform
rotation leaves the original law unchanged.

We can add a small multiple of any polynomial \(P(\cos u)\) to the
averaged (2) provided \(P\) vanishes to order at least three at
both \(1\) and \(-1\). Put \(D(x)=2\pi P(\cos(\pi-x))\). Choose a
smooth nonnegative density \(\psi\) supported inside \((1/3,2/3)\)
and set on the triangle
\[
 Q(x,y)=\frac{D(x)}{\pi-x}\psi\left(\frac{y}{\pi-x}\right),
 \qquad K=(\partial_x-\partial_y)\partial_x Q.
\]
Extend by zero outside. The extension of \(Q\) is twice continuously
differentiable. At \(x=0\) it vanishes to order six and near the
opposite vertex it is \(O((\pi-x)^5)\), losing at most one power
per derivative. On the support of \(K\), \(y,z\) are comparable
to \(\pi-x\). Thus \(|K|\le C'\sin x\sin y\sin z\). At the vertex
both the upper estimate and the product are of order at most
\((\pi-x)^3\), with the product also bounded below by a positive
multiple of that power. At \(x=0\) the derivative is \(O(x^4)\).

The signed density \(K\,dx\,dy\) projects to \(D''(x)\,dx\) in
the first coordinate since the \(y\) derivative integrates to zero.
Its other two projections vanish. For the second, integrate the
outer \(\partial_x\) after commuting derivatives. For the third,
\(\partial_x-\partial_y\) differentiates along \(x+y=\pi-z\).
In particular its total mass is zero. By (1) adding \(\epsilon K\)
to the original density is admissible for sufficiently small
\(\epsilon>0\). Two integrations by parts give the change in (2) as
\[
 \frac{\epsilon}{2\pi}\int_0^{\pi-u}(\pi-u-x)D''(x)\,dx
   =\epsilon P(\cos u).
\]
Choose a uniform rotation and uniform color permutation after
sampling the arcs. This realizes the entire curve on one circle,
including all finite joint laws. Reflection of the angle extends
the pair formula by stationarity.

## Hermite weights and the endpoint

Take \(P(r)=r(r-.91)(.98-r)(1-r^2)^3\). The constant coefficient
is unchanged, as is the sum of all coefficients. Every positive
degree has strictly positive Hermite mass for the tripod. For a
degree \(n\) not divisible by three, the homogeneous harmonic
\((X_1+iX_2)^n\) has a nonzero sector integral. At positive multiples
of three use
\[
             (X_1+iX_2)^{n-2}(|X|^2-2(n-1)).
\]
This is a degree \(n\) OU eigenfunction by applying
\(\Delta-X\cdot\nabla\). Its angular integral is nonzero and the
radial factor integrates to \((2-n)\mathbb E|X|^{n-2}\).
Thus for small enough \(\epsilon\) every coefficient of
\(T+\epsilon P\) of positive degree stays positive, since only
finitely many change.

Finally mix the circle law with probability \(\epsilon^2\) with
the sum modulo three of two independent original tripod processes.
Its agreement curve is
\[
 B(r)=T(r)^2+(1-T(r))^2/2=1/3+\tfrac32(T(r)-1/3)^2,
\]
because each nonzero color difference has the same probability.
This preserves stationarity and uniform color symmetry, or one
can independently permute all colors at the end. Now
\(S=(1-\epsilon^2)(T+\epsilon P)+\epsilon^2B\) has the required
Hermite weights. For \(0<r<1\), \(1/3<T(r)<1\) gives \(B<T\).
The signs of \(P\) give the asserted strict comparisons, since
at .95 the positive linear term dominates the quadratic loss.
The [tripod formula](THREE_CELL_SCALED_HERMITE_CHORD.md) gives
\(1-T(\cos u)\sim 3u/(2\pi)\) at zero, so the limiting ratio is
\(1+\epsilon^2\).

More generally choose any \(0<l<r_0<h<1\) and replace the two
interior factors of \(P\) by \((r-l)(h-r)\). The same proof gives
strict loss on \((0,l]\cup[h,1)\) and strict gain at \(r_0\) for
small enough \(\epsilon>0\). Thus any open interval left between
scalar value comparisons can hide a violation in this relaxation.

This separates consistency on one circle from the missing
requirement that the labels arise from one common function of the
Gaussian input across different circles. The conclusion concerns
only inequalities in the listed data. It leaves comparisons using
that common function open.
