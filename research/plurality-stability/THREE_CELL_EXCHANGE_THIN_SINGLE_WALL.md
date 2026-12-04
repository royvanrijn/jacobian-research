# Thin exchanges along one simplex interface lose uniformly

Consider the cylindrical regular three-cell simplex \(T\) in
any ambient Gaussian dimension \(d\ge2\) and fix \(r\in(0,1)\).
Choose one oriented pair \(i,j\), let \(u\) be its pair normal
coordinate, and write \(y\in\mathbb R^{d-1}\) for the other
coordinates, including its axial tangent coordinate \(w\).
Take the normal orientation so \(T_j\) is on \(u>0\) when
\(w\ge0\), and \(T_i\) is on \(u<0\).

Let \(C\) be any balanced ordinary modification of \(T\)
supported in \(\{|u|\le\delta,\ w\ge0\}\). Assume every
change is between these two labels. Then for a sufficiently
small explicitly bounded \(\delta\), every nontrivial
modification strictly decreases \(S_r(T)\).
No graph assumption and no restriction on the tangential
or auxiliary coordinate support is needed. In a complementary
exchange with a hypothetical actual maximizing partition,
the other output cannot improve by maximality. Thus this
rules out a gain from a thin, single-wall swap, even at a
coincident adjusted-score line and uniformly as the copy
correlation tends to one.

## Exact normal masses and the quadratic bound

Let \(f_+(y),f_-(y)\) be the Gaussian masses of the changed
normal sections on \(u>0\) and \(u<0\), respectively, divided
by \(\phi(0)\). Put \(h=f_+-f_-\) and \(g=f_++f_-\).
Exact balance gives \(\int h\,d\gamma_{d-1}=0\).
The speed \(h\) is supported on the chosen facet and is a
legitimate balanced Gaussian \(L^2\) facet speed.

Write \(\sigma=\sqrt{1-r^2}\), and set
\[
 b_r=\frac r{1-r},\quad
 K_r=\frac{e b_r}{\sigma},\qquad
 L_r=\frac1{\sqrt6}\left(\frac r\sigma\right)^3 .
\]
On \(|u|,|u'|\le\delta\le\min(1,b_r^{-1/2})\), the normal
Mehler kernel differs from \(1/\sigma\) by at most
\(K_r\delta^2\). Indeed the exponent relative to its value
at zero is at most \(b_r\delta^2\le1\) in absolute value,
and \(|e^v-1|\le |v|e^{|v|}\).
If \(D=1_C-1_T\), then its smoothed squared norm changes by
an error bounded using positivity and tangential contraction:
\[
 Q_r(D)\le \frac{2\phi(0)^2}{\sigma}
                      \langle h,T_rh\rangle_{\gamma_{d-1}}
                 +2\phi(0)^2 K_r\delta^2\|g\|_2^2.           \tag{XS1}
\]
Here the coefficient two is the squared norm of the
difference of the two label vectors. In particular
\(\|g\|_2^2\le2(\|f_+\|_2^2+\|f_-\|_2^2)\).

Let \(a_T(y)>0\) be the positive derivative of the simplex
pair score across the facet at \(u=0\). Its uniform lower
bound on \(w\ge0\) is \(a_*=r\phi(0)/\sigma\), by the
explicit normal derivative in (CT2). The pair contrast
is odd in \(u\) by reflection, so its second derivative is
zero at \(u=0\). Its third derivative is bounded by
\((r/\sigma)^3\mathbb E|Z^3-3Z|
 \le\sqrt6(r/\sigma)^3=6L_r\),
by differentiating the conditional Gaussian and applying
Cauchy–Schwarz. Taylor's inequality then bounds the own-label
score margin at distance \(|u|\) below by
\((a_T(y)-L_r\delta^2)|u|\).
Packing normal Gaussian mass at zero, using density at most
\(\phi(0)\), gives for either changed normal section
a first moment at least \(\phi(0)f_\pm(y)^2/2\).
For \(a_*-L_r\delta^2\ge0\), this proves
\[
 -2\langle D,T_r1_T\rangle\ge
    \phi(0)\int (a_T-L_r\delta^2)(f_+^2+f_-^2)\,d\gamma_{d-1}.
                                                               \tag{XS2}
\]

## A single facet cannot approximate a rotation speed

For a rotation speed, the active-plane rotation component
distributes its squared norm equally over the three facets.
A mixed-rotation component is a sum of unused coordinates
with coefficients \(n_e\cdot v\) on facet \(e\), where the pair
normals satisfy \(\sum_e n_en_e^{\mathsf T}=(3/2)I\)
in the active plane. Thus the squared norm proportion on
any single facet is at most \(2/3\). All components just
described are mutually orthogonal also on each individual
facet, since the unused coordinates are centered
orthonormal linear functions. Hence a speed \(h\) supported
on only one facet has squared distance to the whole rotation
space at least one third of its squared norm. Applying the [full interface gap (S37)](SIMPLEX_INTERFACE_SYMMETRY.md)
with the [normalization (B6)](POSITIVE_CORRELATION_CONTINUATION.md),
this gives
\[
 \frac{2\phi(0)^2}{\sigma}\langle h,T_rh\rangle
       -\phi(0)\int a_T h^2\,d\gamma_{d-1}
       \le -\frac{r\kappa_3(r)\phi(0)}3
                                 \int h^2\,d\gamma_{d-1}.      \tag{XS3}
\]
All displayed integrals use the extension by zero off
\(w\ge0\).

Finally \(f_+^2+f_-^2-h^2=2f_+f_-\ge0\). Let
\(\zeta_r=\min\{a_*,r\kappa_3(r)/3\}>0\). Combining (XS1),
(XS2), and (XS3) gives
\[
 S_r(C)-S_r(T)
 \le -\phi(0)
    [\zeta_r-(L_r+4\phi(0)K_r)\delta^2]
                \int(f_+^2+f_-^2)\,d\gamma_{d-1}.             \tag{XS4}
\]
In particular choose
\[
    \delta\le\min\left\{1,b_r^{-1/2},
           \sqrt{\frac{\zeta_r}{2(L_r+4\phi(0)K_r)}}\right\}.
\]
The right side is strictly negative unless the changed
normal masses vanish almost everywhere. These constants
do not involve the geometry or coupling of the other
partition. They are positive uniformly on compact
interior correlation bands. This restriction to one tagged
simplex interface excludes the possibility of coordinating
changes on multiple facets to approximate a geometric rotation.

## Several thin facets at bounded tangential radius

For a fixed \(R>0\), the same strict conclusion holds
for a balanced modification whose transfers on each pair \(e\)
are in that pair's tube \(|u_e|\le\delta,\ 0\le w_e\le R\).
Use the same fields \(f_{e,\pm},h_e,g_e\) for the actual
transfers on each tag. The physical change sets for different
tags are disjoint, even if the allowed tubes meet.
Exact balance now says the full signed speed \(h\) is balanced.

Every rotation speed has at least the fraction
\[
   \tau_R=\min\left\{2\Phi(-R),\
                              2\int_R^\infty w^2\,d\gamma_1(w)\right\}
\]
of its squared norm beyond \(R\) on the tagged rays. The
first fraction applies to mixed rotations and the second to
the active-plane rotation. Their orthogonality also holds
after restriction to \(w>R\), since the auxiliary linear
functions have zero mean. By Cauchy–Schwarz against normalized
rotations, the squared distance of \(h\) to their space is
at least \(\tau_R\|h\|^2\).

Let \(C_{r,R}\) bound the norm of the gradient in either
active-plane argument of \(M_r^{[2]}(x,y)\) when
\(|x|,|y|\le R+1\). This is finite and explicit. For
example the Gaussian kernel formula gives
\[
   C_{r,R}=\frac{(r+r^2)(R+1)}{(1-r^2)^2}
                         \exp\left(\frac{r(R+1)^2}{1+r}\right).
\]
Replacing both active-plane arguments by their respective
projections to the reference rays changes this kernel by at
most \(2C_{r,R}\delta\) for \(\delta\le1\).
The auxiliary kernel is unchanged. For the error pairing
integrate each \(g_e\) in its tangential variable with
Gaussian measure. The resulting auxiliary \(L^2\) norms
are at most \(\|g_e\|_2\), by Cauchy–Schwarz. The auxiliary
Mehler operator is a contraction. Since each label
incidence product has absolute value at most two,
the error in \(Q_r\) is therefore at most
\[
  4\phi(0)^2 C_{r,R}\delta
      \left(\sum_e\|g_e\|_2\right)^2
 \le 24\phi(0)^2 C_{r,R}\delta
               \sum_e(\|f_{e,+}\|_2^2+\|f_{e,-}\|_2^2).
\]
The projected interaction is exactly the interaction part
of the full facet form. The signed linear estimate (XS2)
sums over the disjoint transfer sets. Applying (S37) with
the rotation distance above in the same combination as
(XS4) gives strict relative loss once
\[
 L_r\delta^2+24\phi(0) C_{r,R}\delta
           < \min\{a_*,\,r\kappa_3(r)\tau_R\}.
\]
Thus finitely supported thin changes on several common
walls also lose uniformly in the coupling. The margin
decreases with \(R\), as seen in the rotation tail.
