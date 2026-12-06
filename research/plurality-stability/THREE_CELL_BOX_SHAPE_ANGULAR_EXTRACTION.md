# Angular extraction using the shape of the box deficit

For two circular slices and one label with respective widths \(p,q\),
let \(F(t)\) be the reflection-averaged angular pairing function and
\(F^*(t)\) its centered-arc analogue. The angular variable is in turns.
Write
\[
  G(s)=\int_0^s(F^*(t)-F(t))\,dt,\qquad
  \ell=\tfrac12|p-q|,\qquad h=\tfrac12\min(p+q,2-p-q).
\]
Circular rearrangement for a box kernel gives \(G\ge0\), with
\(G(0)=G(1/2)=0\) by the equality of angular means. Two additional
shape restrictions follow from the overlap bounds:
\[
  G\text{ is nondecreasing on }[0,\ell],\qquad
  G\text{ is nonincreasing on }[h,1/2].                         \tag{BS1}
\]
Indeed \(F^*\) attains the upper overlap \(\min(p,q)\) on the first
interval and the lower overlap \(\max(0,p+q-1)\) on the second.
The latter statement follows by complementing both intervals if
\(p+q>1\).
[Box-deficit formulation](THREE_CELL_PAIR_KERNEL_ONE_HOT_OBSTRUCTION.md#integrating-the-cut-against-angular-box-deficits)

Set \(z_b=\cos(2\pi h)=\cos(\pi(p+q))\),
\(z_e=\cos(2\pi\ell)\). For a real function \(P\) of \(z=\cos(2\pi s)\),
write \(R(z)=e^{az}-P(z)\). The residual contribution to the angular
loss is nonnegative whenever
\[
 \begin{array}{ll}
 R(z_b)\ge R(z)&(-1\le z\le z_b),\\
 R'(z)\ge0&(z_b\le z\le z_e),\\
 R(z)\ge R(z_e)&(z_e\le z\le1).
 \end{array}                                                     \tag{BS2}
\]
In fact the residual is
\(2\int_0^{1/2}2\pi\sin(2\pi s)R'(\cos(2\pi s))G(s)\,ds\).
On the terminal interval in turns, pairing with the nonincreasing
\(G\) is nonnegative by nonnegativity of each initial integral of the
other factor. The first condition in (BS2) gives exactly those
integrals. On the initial interval in turns, pair with the
nondecreasing \(G\) and use the nonnegative terminal integrals,
given by the third condition. The middle integrand is nonnegative
by the second condition. This argument also applies if either
interval degenerates.

The middle condition is necessary for a bound based only on the
sign and shape of \(G\) above: a smooth nonnegative bump with compact
support in the open middle interval, zero elsewhere, satisfies
those conditions. If the pointwise upper and lower bounds on
\(F\) are also retained, the bump can be scaled down so its
derivative stays within their strict bounds in that open interval.
This necessity holds for the scalar box-shape relaxation.

## Explicit degree-one and degree-two coefficients

Write \(f(z)=ae^{az}\) and
\[
  E_a(u,v)=
     \begin{cases}(e^{av}-e^{au})/(v-u),&u<v,\\ f(v),&u=v .
     \end{cases}
\]
The coefficient \(\lambda=E_a(-1,z_b)\) makes \(P(z)=\lambda z\)
satisfy (BS2). For the first condition, secants ending at \(z_b\)
increase with the value of their starting point. On \(z\ge z_b\),
\(\lambda\le f(z_b)\) gives the derivative inequality. Thus the
full angular loss is at least \(E_a(-1,z_b)\Delta_1\), where
\(\Delta_1\) is the aligned loss at the first cosine harmonic.
This improves the uniform derivative coefficient \(a e^{-a}\)
whenever \(a>0\) and \(z_b>-1\).

For a valid label tradeoff
\(\Delta_2\ge-K\Delta_1\) with \(0\le K\le4\), put \(z_0=-K/4\).
The following coefficient is valid for the full angular loss:
\[
 \mathcal W(a,z_b,K)=
 \begin{cases}
    f(z_0),&z_b\le z_0,\\
    E_a(2z_0-z_b,z_b),&z_0\le z_b\le 1+2z_0,\\
    E_a(-1,z_b),&z_b\ge1+2z_0 .
 \end{cases}                                                     \tag{BS3}
\]
It multiplies \(\Delta_1\). The first case uses the ordinary
supporting tangent to \(f\) at \(z_0\). The last uses the
first-mode secant alone. For the middle case use a tangent to
the convex function
\[
   S(y)=E_a(z_b+y,z_b)
       =a e^{a z_b}\int_0^1 e^{a y u}\,du,\qquad
          -1-z_b\le y\le0
\]
at \(y_0=2(z_0-z_b)\). To express that tangent as the secant of
\(P(z)=\lambda z+\mu(2z^2-1)\), choose
\(2\mu=S'(y_0)\) and \(\lambda=S(y_0)+K\mu\).
Then \(\lambda,\mu\ge0\) and the tail secant
\(\lambda+2\mu(2z_b+y)\) equals the tangent to \(S\).
It lies below \(S\), proving the first condition in (BS2).
At \(z_b\) the derivative of \(P\) is at most \(f(z_b)\) by the
endpoint secant bound, and
\(P''=4\mu=2S'(y_0)\le2S'(0)=f'(z_b)\).
Convexity of \(f\) gives the derivative inequality everywhere
to the right of \(z_b\). Therefore the other two conditions hold
and \(\lambda-K\mu=S(y_0)\), as claimed.
[Label-dependent tradeoffs](THREE_CELL_WEIGHTED_ANGULAR_EXTRACTION.md)

## A stronger directed comparison on the same .995 profile

For equal-pair profiles \(p(t)=(x(t),(1-x(t))/2,(1-x(t))/2)\),
the two spectator coefficients in (BS3) agree. They can be used
jointly with the different first-label coefficient.
For any positive radial weight within an annulus of constant width,
average the three actual first moments using its normalized weight.
The averaged moments still close and obey the same three cap
lengths. Write
\(\beta=\cos(\pi x/2)/\pi\) and \(0\le y\le\sin^2(\pi x/2)\).
With shared label weights \(w_1,w_2,w_2\) for the annulus pairs,
the exact weighted cap optimization reduces to
\[
  2\sum_{j,k}\beta_j\beta_k
   \left[(2w_{1,jk}+w_{2,jk})\sqrt{y_jy_k}
               +w_{2,jk}\sqrt{(1-y_j)(1-y_k)}\right].
\]
This follows by centering on the label plane and conjugating both
Grams by the exchange of labels two and three. The weight commutes
with that exchange and fidelity is jointly concave. The centered
Gram is diagonal after averaging, with maximal entries \(6\beta^2y\)
and \(2\beta^2(1-y)\). The first is multiplied by
\((2w_1+w_2)/3\) and the second by \(w_2\).
A shared orientation realizes those moment choices with two
spectator arcs and their complement.
[Equal-pair cap comparison (EP1)](THREE_CELL_EQUAL_PAIR_ANGULAR_MOMENTS.md)
· [Weighted fidelity (WAM1)](THREE_CELL_EXACT_ANGULAR_MOMENT_ENVELOPE.md#wam1-exact-comparison-with-a-separate-weight-for-each-label)

For the directed lower, subdivide survival-coordinate panels into
three equal parts. On each panel product lower-bound
\(\mathcal W(a,z_b,K)/a\) by four midpoint Jensen evaluations
of its interval-average form, or the single exponential in
the first case of (BS3). Exponential at a fixed cosine is
monotone in \(a\). Use the lower endpoint if the cosine is
positive and the upper endpoint if it is negative.
Keep the common positive radial factor
\[
 \frac{2\rho}{d^2}\sqrt{tu}\,e^{-\rho^2(t+u)/d},\quad d=1-\rho^2,
\]
against ordinary radial measure. Its marginal panel masses are
incomplete Gamma integrals of shape \(3/2\). The proof codes
each panel-product weight by a lower endpoint. It drops the
tail products and core-core products, whose discarded loss is
nonnegative.

The cap optimization is upper bounded by its tangent in \(y\)
at the upper cap. For each positive coordinate, use
\(\sqrt{y_jy_k}\le (y_j s_k/s_j+y_k s_j/s_k)/2\)
with \(s_i=\sin(\pi x_i/2)\), and the corresponding inequality
with \(\cos(\pi x_i/2)\) for the complementary component.
A zero first-label width fixes its \(y\) coordinate to zero.
Both resulting terms are affine on the entire cap box. The
checker maximizes each linear coefficient on that box, preserving
the same two shared cap components when it forms the coefficient.

At \(\rho=199/200\), the directed bound on the loss from aligned
arcs exceeds \(2.70408\cdot10^{-5}\) for **every** ordinary
realization of the \(158\)-annulus fixture. The same calculation
without using the new tail secants gives a bound of
\(2.7040837673\cdot10^{-5}\), close to the tail-aware value
\(2.7040844248\cdot10^{-5}\). Both loss lower bounds fall below the independently aligned excess
above \(7.52277205616\cdot10^{-5}\). Combining either with the
[five-vertex pressure](THREE_CELL_PAIR_KERNEL_ONE_HOT_OBSTRUCTION.md)
requires a separate allocation argument.

    .venv/bin/python -B research/plurality-stability/check_three_cell_box_shape_two_mode_995.py --modes two-tail two --split 3

[Directed weighted checker](check_three_cell_box_shape_two_mode_995.py)

## The residual quadratic obstruction survives the box-shape relaxation

For the ordinary untwisted consecutive trial in the
[.995 signed two-mode obstruction](THREE_CELL_SIGNED_TWO_MODE_NO_GO_995.md),
the first label has no angular alignment loss. For either
spectator label write \(b=(1-x)/2,\ c=(1-y)/2\) and
\(z_\star=\Delta_2/(4\Delta_1)\) where \(\Delta_1>0\).
The explicit arc phases in that proof give
\[
 z_\star=\cos(\pi b)\cos(\pi c)
             \cos^2(\pi(x-y)/4).
\]
The fixture's widths satisfy \(0\le x,y<9/25\). Therefore
\(b,c> 8/25\), \(b,c\le1/2\), and
\[
 \cos(\pi(b+c))<0\le z_\star<1/2
                <\cos(\pi|b-c|).
\]
The middle upper bound uses \(\cos(8\pi/25)<1/\sqrt2\),
and the last follows from \(|b-c|<9/50<1/3\).
Thus the point \(z_\star\) lies strictly in the unsaturated
middle region for each nonzero spectator loss.
For **any signed** quadratic \(P(z)=\lambda z+\mu(2z^2-1)\)
satisfying (BS2), the necessary middle derivative inequality at
that point gives
\[
 \lambda\Delta_1+\mu\Delta_2
   =\Delta_1 P'(z_\star)
   \le \Delta_1 ae^{az_\star}.
\]
The ordinary supporting tangent attains this bound for this
particular trial pair. When \(\Delta_1=0\) both losses vanish.
The argument applies even to different quadratic polynomials per
label and radial pair. The existing directed upper for the integrated
extracted loss of the same ordinary realization therefore carries over
without a new quadrature. The relaxed gain still exceeds
\(1.37854037460\cdot10^{-5}\) under the enlarged class of quadratic
extractions whose remainder is handled by (BS2), even if the extracted
assignment is optimized jointly across all radii. Higher angular degrees and stronger middle box-deficit constraints
are outside the scope of this obstruction.

[Directed obstruction](check_three_cell_signed_two_mode_no_go_995.py)
· [Exact .995 fixture](three_cell_signed_two_mode_no_go_995.json)
