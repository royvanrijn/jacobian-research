# Acutely opening interface corners are unstable on long two-tag collars

Let \(A\) be an actual ordinary balanced planar Gaussian noise
stability maximizer. Put
\[
 b=\sqrt{(1-r^2)/r},\qquad \beta=\frac{1-r}{2(1+r)},\qquad
 R_*^2=-\frac{1+r}{1-r}\log r .
\]
Suppose two distinct-tag regular interface arcs issue from a
common point \(p\), are disjoint off \(p\), and each has a
tag-preserving portion of arclength \(20b\) inside \(B_{R_*}\).
Orient the two incidence vectors towards their shared label, so
the dot product is one, with own-tag weight two. Parametrize the
arcs by arclength from \(p\), as \(X_+(u)\), \(X_-(v)\).
The following condition is impossible:
\[
       |X_+(u)-X_-(v)|^2\le u^2+v^2-uv
                          \quad (0\le u,v\le4b).              \tag{ACU1}
\]
There is no slope or transverse width hypothesis away from the
first \(4b\). No other interfaces are excluded from the ball.
This applies to a corner along a mixed-tag bounded face, or to
one isolated rank-one cusp point with long enough arms.
For example (ACU1) holds if the initial opening is at most
\(17/20\) radians and the tangent on each of the initial
\(4b\) pieces deviates by at most \(1/20\) radians from its
own initial tangent. The secant directions then make angle
at most \(19/20\) and their lengths are at least the relevant
arclengths times \(\cos(1/20)\). Using the upper arclength
bound for the two individual squares and the lower bound for
the positive cosine in the mixed term gives (ACU1).

## Exact arclength calculation

Write the joined path as \(X(s)\), \(-L<s<L\), where
\(L=20b\), with \(X_-(v)=X(-v)\). Set
\(g(s)=\cos(\pi s/(2L))\) on this interval and zero elsewhere.
Test first extra-coordinate stability with speed
\[
       g(s)\exp\left[\frac{|X(s)|^2}{2(1+r)}\right]
\]
on the two arcs, using the shared-label orientation. The
conjugated kernel from (KC7) leaves a constant arclength
density. The local score-gradient bound
\(a\le2r\phi(0)/\sqrt{1-r^2}\) gives the necessary inequality
\[
 \iint c(s,t)e^{-|X(s)-X(t)|^2/(2b^2)}
                   g(s)g(t)\,ds\,dt
   \ \le\ 2\sqrt{2\pi}\,b\,\sqrt r\,e^{\beta R_*^2}
                      \|g\|_{L^2(ds)}^2
   =2\sqrt{2\pi}\,b\,\|g\|_{L^2(ds)}^2 .                       \tag{ACU2}
\]
Here \(c=2\) on the same side and \(1\) on opposite sides.
The compactly supported speed is obtained by regular-arc
approximation, using (G20) and bounded densities.
[Conjugated arclength kernel and stability](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md#binary-loops-at-arbitrary-length-inside-a-fixed-physical-disk)

Every chord is at most the arclength difference \(|s-t|\).
Begin with the straight one-tag comparator, whose double
integral is \(2\sqrt{2\pi}b\langle g,J_bg\rangle\), where
\(J_b\) denotes convolution by the Gaussian density of
standard deviation \(b\). Its deficit relative to the right
side of (ACU2) is at most
\[
 \sqrt{2\pi}\,b^3\|g'\|_2^2
        =\frac{\sqrt{2\pi}\,\pi^2}{80}\,b^2<.311b^2.
\]
Use either the Fourier multiplier inequality
\(1-e^{-b^2\xi^2/2}\le b^2\xi^2/2\), or the Gaussian
translation average and the fundamental theorem of calculus.
Changing the coefficient on opposite sides from two to one
costs at most \(2b^2\), since \(g\le1\) and
\(\int_0^\infty\!\int_0^\infty
e^{-(u+v)^2/(2b^2)}\,du\,dv=b^2\).
Every actual chord can now replace its arclength distance
with no loss. On the first \(4b\) on each side, condition
(ACU1) gives the additional gain
\[
  2b^2(.95)^2\int_0^4\!\int_0^4
      \left[e^{-(u^2+v^2-uv)/2}
                       -e^{-(u+v)^2/2}\right]du\,dv .
\]
We used \(g\ge\cos(\pi/10)>.95\) on these pieces, and the
factor two accounts for both orders of the pair. The positive
quadrant integral of the first integrand without truncation
is \(4\pi/(3\sqrt3)\): in polar coordinates integrate the
radial coordinate first, then
\(\int_0^\infty dz/(z^2-z+1)\).
The corresponding full straight integral is one. The
first integral lost outside the square is at most
\(\sqrt\pi e^{-4}\), using
\(u^2+v^2-uv\ge(u^2+v^2)/2\) and a Gaussian
tail estimate on either coordinate. Hence the bracket
integral over the square exceeds \(1.38\). The additional
gain is therefore greater than \(2b^2(.95)^2(1.38)\),
which exceeds the sum \((2+.311)b^2\) of the two debts.
This contradicts (ACU2).

The proof gives a parametric angle form. Replace \(uv\) in
(ACU1) by \(2q\,uv\), where \(q\in[0,1)\), and let the
corner window and cutoff lengths be \(A_0b\) and \(L_0b\).
The full quadrant interaction of the bent model is
\((\pi-\arccos q)/\sqrt{1-q^2}\) in units of \(b^2\).
If this is larger than two, first choose a finite
\(A_0\) so the corner gain exceeds the switch debit,
then a large \(L_0\) to absorb the taper loss.
In both the explicit and parametric forms an acute kink
must lose the indicated secant geometry within a few noise
lengths, or meet another junction before entering the long
collar. The estimate does not give a rank-two triple from
coarse model proximity. Small lenses and junctions with
strong early bending remain possible under these hypotheses.

This comparison uses the positive same-tag Gaussian
arclength kernel and a compact speed test. Cinti, Serra and Valdinoci obtain flatness for scalar stable
sets under their kernel hypotheses in Theorem 1.14. The
mixed-tag switch cost here comes from the three-cell incidence
vectors and the explicit Gaussian arclength kernel.
[Cinti, Serra and Valdinoci, quantitative flatness for stable nonlocal minimal surfaces](https://arxiv.org/abs/1602.00540)

[Exact arithmetic replay](check_three_cell_acute_interface_corner.py).
