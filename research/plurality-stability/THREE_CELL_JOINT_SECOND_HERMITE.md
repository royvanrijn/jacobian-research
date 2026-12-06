# Joint radial and angular bounds on the aligned second Hermite weight

For every balanced measurable three-label width profile, the
independently centered arc indicators have total second Hermite
weight strictly below \(.259\). A joint bound on the same radial
and angular moments also makes the angular part tend to zero
as the radial part approaches its maximum. The corresponding
\([.892,.920]\) right endpoint debit with pointwise strict left
loss is below \(.001562\).

Write \(d\nu(t)=e^{-t}dt\), \(t=|x|^2/2\), and
\[
 R_i=\int(t-1)p_i(t)\,d\nu(t),\qquad S_i=\int t\,g(p_i(t))\,d\nu(t),
 \qquad g(v)=\frac{\sin(2\pi v)}{2\pi}.
\]
In each label's fixed angular frame, the degree-two basis
consists of the radial function \(t-1\) and the two functions
\(t\cos(2\theta),t\sin(2\theta)\). Thus \(W_2=|R|^2+|S|^2\).
The usual separate estimate is \(|S|^2\le9/(16\pi^2)\).
[Normalization and separate cap](THREE_CELL_SCALED_HERMITE_CHORD.md#a-uniform-second-degree-bound).

## A bound that links the angular and radial parts

Order the three labels so that \(R_1\le R_2\le R_3\). Use
\(t_1=\log(3/2)\), \(t_2=\log3\), \(q_j=e^{-t_j}\).
Let \(p^*\) be the ordinary pure radial profile that orders its
labels on the three consecutive equal-mass intervals cut at
\(t_1,t_2\). Its moment vector is
\[
 R^*=(-q_1t_1,q_1t_1-q_2t_2,q_2t_2).
\]
Put \(P_j=\sum_{i\le j}p_i\) and let
\(b_j(t)=1_{\{t\le t_j\}}\). The balance of each cumulative label
set gives equal mass on the two sides of the discrepancy:
\[
 m_j=\int_0^{t_j}(1-P_j)\,d\nu
         =\int_{t_j}^\infty P_j\,d\nu .
\]
The two first absolute moments \(\delta_j^-,\delta_j^+\) of
that discrepancy are the integrals of \(|t-t_j||P_j-b_j|\)
over the lower and upper sides, respectively. Their sum
\(\delta_j\) satisfies
\[
       \delta_j=\sum_{i\le j}(R_i-R_i^*),\qquad
       R-R^*=(\delta_1,\delta_2-\delta_1,-\delta_2).            \tag{JH1}
\]
Indeed the cumulative signed difference integrates to zero,
and \((t-t_j)(P_j-b_j)\) equals its absolute product.

To minimize the first moment on either side at fixed \(m_j\),
pack the discrepancy next to \(t_j\). With respectively
\(m=m_j\) and \(q=q_j\), its lower and upper moments are at
least \((q+m)\log(1+m/q)-m\) and
\(m+(q-m)\log(1-m/q)\). The second expression has its
continuous interpretation at \(m=q\).
The sum has second derivative \(2q/(q^2-m^2)\ge2/q\) as
a function of \(m\), and value and derivative zero at zero.
It follows that \(\delta_j\ge m_j^2/q_j\).
On the lower packed interval the density is at most \(q+m\),
so \(\delta_j^-\ge m_j^2/(2(q_j+m_j))\) as well.

Let \(u_j=\min(q_j,\sqrt{q_j\delta_j})\).
The weighted total discrepancy is accordingly bounded by
\[
  \int t|P_j-b_j|\,d\nu
  =2t_j m_j+\delta_j-2\delta_j^-
  \le A_j:=2t_j u_j+\delta_j-\frac{u_j^2}{q_j+u_j}.             \tag{JH2}
\]
For the last inequality, \(0\le m_j\le u_j\le q_j\) and the
derivative in \(m\) of \(2t_j m-m^2/(q_j+m)\) is at least
\(2t_j-3/4>0\) on this interval. Also \(A_j\) is nondecreasing
in \(\delta_j\).

The ratio \(g(v)/v\) belongs to \([-1/4,1]\) on \([-1,1]\),
with its continuous interpretation at zero. For the lower bound,
when \(u=2\pi|v|\in[\pi,4]\), use
\(-\sin u\le u-\pi\le u/4\). For \(u\ge4\), use
\(-\sin u\le1\le u/4\). Therefore
\(|g(v)-3v/8|\le5|v|/8\).
Apply this to \(v=p_i-p_i^*\), using periodicity of \(g\) and
the fact that the reference entries are integers. The mean
of \(t(p-p^*)\) is \(R-R^*\) by balance. At every \(t\), if
\(i\) is the pure radial label, then
\(|p-p^*|\le\sqrt2(1-p_i)\le\sqrt2\sum_{j=1}^2 |P_j-b_j|\).
Consequently
\[
                   |S|\le
   \tfrac38|R-R^*|+\tfrac{5\sqrt2}{8}(A_1+A_2).               \tag{JH3}
\]
All the quantities on the right are functions of the two
radial moment coordinates in (JH1).

## Directed cap and interpolation

The replay bounds the right side of \(|R|^2+|S|^2\) by using
(JH3) and the separate angular cap together. It subdivides
\([0,1/2]^2\) in \(\delta_1,\delta_2\) and excludes boxes
violating the necessary ordering inequalities in (JH1) or
the bounds \(R_1\le0\le R_3\).
It bounds the two squared norms by convexity at the vertices
and evaluates (JH2) at the coordinate upper endpoints.
Every feasible box gives \(W_2<.259\). The replay also gives
the following implications using the same joint moments.

| Lower bound on \(|R|^2\) | Strict upper bound on \(|S|^2\) |
| ---: | ---: |
| \(.210\) | \(.017\) |
| \(.213\) | \(.0086\) |
| \(.215\) | \(.0035\) |

In the exact simplex tangent comparison (SHC), replace \(C_2\)
by \(C=.259\). The normalized Hermite series in the squared-rate
coordinate has its only potentially concave term
\((W_2-C)\sqrt s\), which is convex by (JH3) and the directed cap.
Using the exact simplex value gives a debit
\[
 D_C=b\,[q(b^2)-q(a^2)-(b^2-a^2)q'(a^2)]
     =.0015618027734\ldots ,
 \qquad q(s)=\frac{S_{\sqrt{s}}(T)-1/3}{\sqrt s}-C\sqrt s
\]
where \(a=.892\), \(b=.920\). A right deficit of \(.001562\)
suffices for the join when the same width law has pointwise
strict loss at \(a\).
[Exact simplex tangent comparison](THREE_CELL_SCALED_HERMITE_CHORD.md#exact-simplex-tangent-when-only-left-strictness-is-available).

## The perimeter anchors leave the spectral obstruction

For completeness the aligned curve of an actual maximizer in
\([.892,.920]\) also satisfies the lower anchors
\[
                   B_\sigma\ge
             1-\sqrt{2/\pi}\,1.44\,\arccos\sigma
                     \quad (0\le\sigma<1).                    \tag{JH4}
\]
For an ordinary planar maximizer the total interface perimeter
is at most \(1.44\), using the derivative bound in (WP1).
Each label's circular symmetrization preserves Gaussian mass
and decreases its Gaussian perimeter. Apply the localized
perimeter inequality of Cagnetti, Perugini and Stöger,
Theorem 1.1, to the cell truncated in a bounded ball. Their
inequality is on arbitrary Borel radial sets, so integration
against the Gaussian radial density and exhaustion give the
Gaussian-perimeter comparison. Half the sum of the three
symmetrized perimeters is therefore at most \(1.44\).

For a smooth function, follow \(X_\theta=X\cos\theta+Y\sin\theta\)
for independent standard Gaussians \(X,Y\). The velocity is
standard Gaussian independent of \(X_\theta\); integrating
the absolute directional derivative gives
\(\mathbb E|f(X_\theta)-f(X)|\le
\sqrt{2/\pi}\,\theta\int|\nabla f|\,d\gamma\).
Approximate the symmetrized indicators by smooth functions
in Gaussian \(BV\) with convergence of their variations.
Half the sum of the three bounds proves (JH4), even when
the centered arcs overlap across labels.
[Projected perimeter bound (WP1)](THREE_CELL_D900_PROJECTED_PERIMETER_PRICE_0920.md#a-sign-preserving-price)
· [Cagnetti, Perugini and Stöger, Theorem 1.1](https://link.springer.com/article/10.1007/s00526-020-01786-6).

Even with all the anchors (JH4), all simplex upper anchors to
the left of \(a\), and the degree-two cap, a formal
nonnegative spectrum needs a debit within \(10^{-14}\) of
\(D_C\). This is a statement about spectral weights.
Let \(V(r)=S_r(T)-1/3\), and start with a spectrum supported at
degrees \(1,2,3,N\), \(N=400\), with \(W_2=C\).
Choose \(W_1,W_3,W_N\) to have total mass \(2/3\) and for
\(Q(r)=\sum W_n r^n\) to satisfy \(Q(a)=V(a)\),
\(Q'(a)=V'(a)\). Its three weights are respectively about
\(.14385,.16203,.10179\). The directed checker encloses
the defining linear solution, with \(\sum_{n\le3}nW_n<1.16\)
and \(W_N<.103\).

On \(0<s\le a^2\), the difference
\(q(s)-(Q(\sqrt s)/\sqrt s-C\sqrt s)\) is strictly convex.
The simplex term has curvature at least
\((C-9/(16\pi^2))/(4s^{3/2})\). The only curvature
of the reduced trial spectrum is that of \(W_Ns^{(N-1)/2}\).
The comparison follows from its upper at \(a^2\) after
multiplication by \(s^{3/2}\). The trial touches value and slope
at \(a\) and its debit at \(b\) lies in
\([D_C-10^{-14},D_C]\), since the excess over its own
transformed tangent is nonnegative and at most \(W_N b^N\)
in the right endpoint value.

The trial also satisfies (JH4) with slack in the coefficient
of \(\arccos\sigma\). Put \(\theta=\arccos\sigma\).
The first three degrees contribute at most \(.58\theta\)
to \(\sum W_n(1-\sigma^n)/\theta\), by
\(1-(\cos\theta)^n\le n\theta^2/2\).
For \(0<\theta\le.15\), use
\(-\log\cos\theta\le\theta^2/(2(1-.15^2/2))\)
and \(1-e^{-x}\le x/(1+x/2)\).
The latter follows by comparing \(x\) to
\(\log((1+x/2)/(1-x/2))\) for \(0\le x<2\), and by the
bound \(1-e^{-x}\le1\) thereafter.
It gives \((1-\sigma^N)/\theta<.51\sqrt N\).
On \([.15,.55]\) and \([.55,1]\) use instead
\(W_N(1-\sigma^N)/\theta\le .103/\theta\).
For \(1\le\theta\le\pi/2\) use the total mass.
Each of these explicit upper bounds lies below
\(1.44\sqrt{2/\pi}\).

Finally, choose \(W_2=C-\epsilon^4\) and solve the same
linear system with \(Q(a)=V(a)-\epsilon^3\) and
\(Q'(a)=V'(a)+\epsilon\) for small positive \(\epsilon\).
All the strict inequalities persist, including the curvature
comparison on \((0,a^2]\) and the perimeter coefficient.
At \(a^2\) the transformed deficit is \(\epsilon^3/a\)
and its derivative is \(-\epsilon/(2a^2)+O(\epsilon^3)\).
Strict convexity implies strict loss throughout \(0<r\le a\).
Taylor expansion at \(a^2\), with bounded second derivative,
then gives negative deficit at \(a^2+k\epsilon\) for a
sufficiently small fixed \(k>0\) and all small \(\epsilon\).
The right endpoint debit tends to the value for the unperturbed
trial. This shows why further improvement in the band
comparison has to use information about the same width law
beyond these spectral and perimeter anchors.

[Directed arithmetic and subdivision checker](check_three_cell_joint_second_hermite.py).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_joint_second_hermite.py
~~~
