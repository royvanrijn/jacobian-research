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

## Shape constraints from actual directed angular shifts

This note concerns the fixed balanced profile in
[three_cell_signed_two_mode_no_go_995.json](three_cell_signed_two_mode_no_go_995.json)
at \(\rho=199/200\). The comparison applies to arbitrary measurable
angular slices. Its numerical consequence is an obstruction to a
specified transport extraction, with an ordinary consecutive-arc trial.

### Actual binary self curvature

Parametrize the circle by turns with normalized Haar measure. For a set
\(F\) of width \(p\), write \(F_s=F+s\),
\(h=\min(p,1-p)\), and let \(A_F\) denote any arc of width \(p\).
For \(s\in[0,1/2]\), set
\[
E_F(s)=|F\setminus F_s|-\min(s,h),\qquad
G_F(s)=\int_0^s E_F(t)\,dt .
\]
Circular rearrangement for the angular box kernel
\(1_{\{\operatorname{dist}\le s\}}\) yields \(G_F(s)\ge0\), since the
deficit for the matching arc is \(2G_F(s)\). If \(h=0\) the set is
constant and all deficits vanish.

The directed triangle inequality implies subadditivity of
\(|F\setminus F_s|\) for real lifts of shifts. For \(0<s\le h\) its arc
baseline is linear, so
\(E_F(s)\le E_F(t)+E_F(s-t)\) for \(0\le t\le s\). Averaging \(t\) gives
\[
E_F(s)\le 2G_F(s)/s,\qquad
\left(G_F(s)/s^2\right)'\le0
\quad(0<s<h).
\tag{ST1}
\]
For \(s\ge h\), the maximum possible directed miss is \(h\) and its
arc benchmark is exactly \(h\), so \(G_F\) is nonincreasing there.
Thus \(G_F(s)/\min(s,h)^2\) is nonincreasing on the entire half-circle.

For \(a>0\), define \(k_a(s)=e^{a\cos(2\pi s)}\),
\(w_1(s)=2\pi\sin(2\pi s)\), and
\(\varphi_a(s)=a e^{a\cos(2\pi s)}\) so \(-k'_a=w_1\varphi_a\).
Write \(L_a(F,G)\) for the aligned-arc minus actual angular pairing
at \(k_a\) and \(\Delta_1(F,G)\) for the same deficit at \(\cos(2\pi s)\).
The layer-cake identities are
\[
L_a(F,F)=2\int_0^{1/2} w_1(s)\varphi_a(s)G_F(s)\,ds,
\qquad
\Delta_1(F,F)=2\int_0^{1/2} w_1(s)G_F(s)\,ds.
\]
Use the nonnegative covariance of the two decreasing functions
\(\varphi_a\) and \(G_F(s)/\min(s,h)^2\) under the measure with density
\(w_1(s)\min(s,h)^2\) to obtain
\[
L_a(F,F)\ge
\frac{\int_0^{1/2} w_1(s)\varphi_a(s)\min(s,h)^2\,ds}
     {\int_0^{1/2} w_1(s)\min(s,h)^2\,ds}\,\Delta_1(F,F).
\tag{ST2}
\]
All integrands are measurable and the weighted products are integrable.
For fixed \(h>0\), the numerator is asymptotic to \(e^a/(2\pi^2a)\)
as \(a\to\infty\), by the quadratic expansion at zero. For example, set
\(u=s\sqrt a\), dominate \(e^{a(\cos(2\pi s)-1)}\) by a Gaussian on
\([0,1/2]\), and use
\(a^{3/2}w_1(u/\sqrt a)\min(u/\sqrt a,h)^2\to4\pi^2u^3\).
Thus the factor in (ST2) is of order \(e^a/a\).
This is a self-pair statement about the same actual angular set.

### Transport between actual binary slices

Let \(F,G\) have widths \(p\le q\), put
\[
\ell=(q-p)/2,\qquad h=\min(p+q,2-p-q)/2,\qquad b(s)=\min(s,h)-\ell
\quad(s\ge\ell),
\]
and suppose \(h>\ell\). The aligned miss
\(m_*(s)=|A_F\setminus(A_G+s)|\) is zero for \(s\le\ell\), equals
\(s-\ell\) for \(\ell\le s\le h\), and is constant \(h-\ell\) thereafter.
This follows by subtracting the short-arc overlap for \(p+q\le1\) or
using complements for \(p+q>1\).
Evenize the actual miss
\[
m_{F,G}(s)=\bigl(|F\setminus(G+s)|+|F\setminus(G-s)|\bigr)/2
\]
and set \(E_{F,G}=m_{F,G}-m_*\), \(G_{F,G}(s)=\int_0^s E_{F,G}(v)\,dv\).
Circular rearrangement gives \(G_{F,G}\ge0\) and its angular box loss
is \(2G_{F,G}\). The pointwise maximum of the actual miss is
\(\min(p,1-q)=h-\ell\), so \(G_{F,G}\) is nonincreasing after \(h\).
If \(h=\ell\) then \(p=0\) or \(q=1\) and both angular deficits vanish.

For any signed shifts \(\theta,\tau\), use the inclusion
\[
F\setminus(G+\theta+\tau)
  \subset (F\setminus(G+\theta))
    \cup \bigl((G+\theta)\setminus(G+\theta+\tau)\bigr).
\]
There is also a version that first moves \(F\) by \(\tau\), leaving the
second miss unchanged by common translation. Applying the same
bounds to negative shifts and subtracting the linear arc baselines gives
\[
E_{F,G}(\ell+t+s)\le E_{F,G}(\ell+t)+E_H(s),
\qquad t,s\ge0,\quad t+s\le h-\ell,\quad H\in\{F,G\}.
\tag{ST3}
\]
Indeed \(h-\ell=\min(p,1-q)\le\min(p,1-p,q,1-q)\), so the self
baseline in this interval is \(s\). Integrate (ST3) over every split
\(u=t+s\) to get
\[
E_{F,G}(\ell+u)\le
\frac{G_{F,G}(\ell+u)-G_{F,G}(\ell)+G_H(u)}{u}.
\tag{ST4}
\]
For \(R(s)=G_{F,G}(s)/b(s)\), (ST4) and tail monotonicity imply
\[
R(v)-R(u)\le
\int_{\min(u,h)-\ell}^{\min(v,h)-\ell}\frac{G_H(s)}{s^2}\,ds
\qquad (\ell<u<v\le1/2).
\tag{ST5}
\]
Dropping \(-G_{F,G}(\ell)/s^2\) in the derivative of \(R\) is allowed
since the arc rearrangement inequality gives \(G_{F,G}(\ell)\ge0\).
No equality of the sets or unproved triangle inequality for their
rearrangement losses is used.

Fix \(0<\eta<h-\ell\), set \(y=\ell+\eta\), and define
\[
d\mu(s)=b(s)w_1(s)1_{[y,\,1/2]}(s)\,ds,\qquad
W_\eta=\frac{\int\varphi_a\,d\mu}{\int d\mu},
\quad
A(z)=\int_y^z(\varphi_a-W_\eta)\,d\mu .
\]
Since \(\varphi_a\) is nonincreasing, \(A(z)\ge0\) and
\(\varphi_a(s)\ge W_\eta\) for \(s\le y\). For any integrable \(R\)
with bounded support away from \(\ell\), write \(M=\int d\mu\) and use
\[
\int(\varphi_a-W_\eta)R\,d\mu
 =\frac1M\int_{u<v}
 (\varphi_a(u)-\varphi_a(v))(R(u)-R(v))\,d\mu(u)d\mu(v).
\]
Using (ST5) and reversing the integrals yields
\[
\boxed{L_a(F,G)\ge
W_\eta\Delta_1(F,G)
 -2\int_\eta^{h-\ell}\frac{G_H(s)}{s^2} A(\ell+s)\,ds .}
\tag{ST6}
\]
In fact the integral over \(u<z<v\) of
\((\varphi_a(u)-\varphi_a(v))\,d\mu(u)d\mu(v)/M\) is \(A(z)\), and
the omitted part before \(y\) has favorable sign. The identity
\(\Delta_1(F,G)=2\int w_1G_{F,G}\), and similarly for \(L_a\),
supplies the factor two. For any auxiliary concentration \(c>0\),
one can pay the debit using
\[
\sup_{\eta\le s\le h-\ell}
 \frac{A(\ell+s)}{s^2 w_1(s)\varphi_c(s)}\,L_c(H,H)
\]
when this supremum is finite. At the endpoint \(h-\ell=1/2\),
this ratio can be read by a limit, since \(A(1/2)=0\).
The self-loss budget must be proved from available angular pair losses
before using (ST6) in an integrated norm argument.

### Directed ceiling of the ideal first-mode route at .995

To assess this mechanism, forgive all self charges and allow
\(\eta=0\), the largest possible weight in (ST6) because only positive
early mass is restored and \(\varphi_a\) is decreasing. Integration by
parts gives its explicit value
\[
W_0(a,\ell,h)=
\frac{\int_\ell^h(e^{a\cos(2\pi s)}-e^{-a})\,ds}
 {h-\ell+(\sin(2\pi h)-\sin(2\pi\ell))/(2\pi)} .
\tag{ST7}
\]
This hypothetical ceiling is for the single first-mode route (ST6),
including optimally choosing the cutoff and bounding the weighted
first-mode loss using any legitimate structural constraints.

For the .995 fixture archived with the earlier [signed two-mode obstruction](THREE_CELL_SIGNED_TWO_MODE_NO_GO_995.md), write circular widths as \((x_i,b_i,b_i)\) on annulus
\(i\), with \(b_i=(1-x_i)/2\). Choose the ordinary consecutive-arc
partition at every radius with common center for label 1 and spectator
centers at \(\pm(1+x_i)/4\) turns. The first-mode loss for the leading
label is identically zero. The two spectator first-mode losses for the
ordered pair \(i,j\) add up to
\[
4\frac{\sin(\pi b_i)\sin(\pi b_j)}{\pi^2}
 \sin^2\bigl(\pi(x_i-x_j)/4\bigr).
\]
Every coefficient is nonnegative. Minimizing the proposed weighted
first-mode loss over all ordinary assignments can only lower this trial
value.

The checker evaluates a rigorous upper for the trial by splitting every
finite radial annulus at its midpoint in \(t=|x|^2/2\). For a radial
rectangle \(I\times J\), use the kernel
\[
d^{-1}\exp\left(-\frac{t+u}{d}+
   \frac{2\rho z\sqrt{tu}}{d}\right),\qquad d=1-\rho^2 ,
\]
against \(dt\,du\), since the radial Gaussian density is already
absorbed. For angular secants partition \([\ell,h]\) at fractions
\(j^2/16^2\). Convexity of \(e^{az}\) gives the chord upper in \(z\)
on each interval. Integrate its weights against \(ds\) using the exact
average of \(z=\cos(2\pi s)\). For \(z\ge0\), the two radial product
upper estimates are from
\[
2\sqrt{tu}\le t+u-\operatorname{dist}(\sqrt I,\sqrt J)^2,\qquad
2\sqrt{tu}\le ct+u/c \quad(c>0).
\]
The second is used for finite rectangles and \(c\) is the square root
of the ratio of radial midpoint coordinates. For \(z<0\), use either
\(e^{2\rho z\sqrt{tu}/d}\le1\) or the bound
\(2\sqrt{tu}\ge t+u-\operatorname{diam}(\sqrt I\cup\sqrt J)^2\)
for finite rectangles. For subtracting the constant-in-angle \(e^{-a}\)
use the first positive-\(z\) product estimate for \(2\sqrt{tu}\),
which gives a lower radial integral when \(z=-1\).
All product integrals are exact elementary exponential formulas with
directed Arb arithmetic. The infinite radial tail belongs to the last
rectangle and is included.

Replay from the canonical checkout:
~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_box_shape_transport_995.py
~~~
The upper expression before one-sided rounding is enclosed as
\(0.0000741148113156517357\) with radius below \(7\cdot10^{-30}\);
the checker claims only \(<7.43\cdot10^{-5}\), over 47,438 radial pairs.
[The directed checker](check_three_cell_box_shape_transport_995.py) reads the exact fixture.
The earlier directed aligned excess is \(>7.52277205616\cdot10^{-5}\).
Thus this ideal single first-mode transport extraction cannot pay the
fixture's aligned excess even with no debit for the actual self losses.
The ceiling concerns this particular transport coefficient. Additional
compatibility charges require separate bounds and a compatible allocation.

A floating-point test of a stronger sampled cumulative two-mode
minorant assuming free monotonicity of \(R\) gave
\(7.18317\cdot10^{-5}\), still below that excess. The resulting degree-two comparison remains numerical. The
true Bessel first harmonic loss of the same ordinary trial was
\(1.30383027\cdot10^{-4}\), and the entire true loss was
\(2.07256738\cdot10^{-4}\). Those are floating-point trial energies
of this one assignment.
The gap points to the need for a sharper inequality tying specific
early box shape or transferable self loss to a common three-label
assignment.

### Three-way joint early anchor for equal-pair widths

For \(F=(F_1,F_2,F_3)\) and \(G=(G_1,G_2,G_3)\) ordinary angular
assignments with width vectors
\((x,(1-x)/2,(1-x)/2)\) and \((y,(1-y)/2,(1-y)/2)\), respectively,
assume \(0\le y\le x\le1/2\). Put \(\ell=(x-y)/4\).
The spectators \(F_2,F_3\) are the narrower sets in their pair
comparisons. For any \(0\le s\le\ell\), disjointness of \(G_2,G_3\)
implies
\[
 |(F_2+s)\cap(F_3-s)|
 \le |(F_2+s)\setminus G_2|+|(F_3-s)\setminus G_3|.
\]
Apply the same inequality with \(s\) replaced by \(-s\) and then
average. The spectator cross arc baselines are zero on this interval.
For \(N_j(t)=|F_j\setminus(F_j+t)|\), disjointness and
\(F_1=(F_2\cup F_3)^c\) give
\[
 |F_2\cap(F_3+t)|+|F_3\cap(F_2+t)|=N_2(t)+N_3(t)-N_1(t).
\]
For \(0\le t\le2\ell\) the three self arc baselines are all \(t\):
\(2\ell\le x/2\le x\) and \(2\ell\le1/4\le(1-x)/2\).
Integration in \(s\) therefore gives the exact common anchor
\[
\boxed{G_{F_2,G_2}(\ell)+G_{F_3,G_3}(\ell)
 \ge \frac{\ell^2}{2}
 +\frac{G_{F_2}(2\ell)+G_{F_3}(2\ell)-G_{F_1}(2\ell)}{4}.}
\tag{ST8}
\]
The bound is attained by the common-center consecutive arcs used above.
The case \(\ell=0\) holds with every term zero.

The proof of (ST6) can retain the dropped term from (ST4). With
\(C_\eta=\int_\eta^{h-\ell}A(\ell+s)/s^2\,ds\) this adds
\(2C_\eta G_{F,G}(\ell)\) to its right side. Substituting
\(A'(z)=(\varphi_a(z)-W_\eta)b(z)w_1(z)\) on \([y,h]\)
and integrating by parts, combine \(A(y)=A(1/2)=0\) and the
constant value \(b(z)=h-\ell\) on the tail to obtain
\[
C_\eta=e^{a\cos(2\pi y)}-e^{-a}-W_\eta(1+\cos(2\pi y))\ge0 .
\tag{ST9}
\]
Thus using the narrower spectator self in (ST6) for both labels,
with \(A,W_\eta,C_\eta\) the common spectator coefficients, gives
\[
\begin{aligned}
\sum_{j=2,3}L_a(F_j,G_j)\ \ge{}&
 W_\eta\sum_{j=2,3}\Delta_1(F_j,G_j)+ C_\eta\ell^2\\
 &+\frac{C_\eta}{2}
    (G_{F_2}(2\ell)+G_{F_3}(2\ell)-G_{F_1}(2\ell))
 -2\sum_{j=2,3}\int_\eta^{h-\ell}
       \frac{G_{F_j}(s)}{s^2} A(\ell+s)\,ds .
\end{aligned}
\tag{ST10}
\]
For \(\eta=0\) the boundary term at \(s=0\) vanishes because
\(A(\ell+s)=O(s^2)\). The truncated integrals converge as
\(\eta\downarrow0\) for the actual sets because \(G_{F_j}(s)=O(s)\)
near zero and the weights \(A(\ell+s)/s^2\) are bounded uniformly in
that limit. The older ceiling on (ST7) concerns the unanchored term
only.

On the .995 fixture, numerical radial quadrature of
\(C_0\ell^2\) adds about \(6.54446\cdot10^{-5}\) to the sampled
\(7.17282\cdot10^{-5}\) from the ideal first-mode cap. The sum is
about \(1.37173\cdot10^{-4}\), against the sampled aligned gain
\(7.60308\cdot10^{-5}\). Choosing \(\eta=(h-\ell)/20\) gives a
sampled sum about \(1.22693\cdot10^{-4}\).
These are ideal sums that omit the new same-slice costs in (ST10).
The numerical headroom identifies a concrete target for paying those
costs. There is no certified gain comparison from (ST10) on the full
fixture yet.

### Pay the same-slice costs with equal-width radial pairs

For an angular convolution kernel \(k\), let
\(L_k(F,G)=\langle 1_{A_p},k*1_{A_q}\rangle-\langle 1_F,k*1_G\rangle\),
with \(A_p,A_q\) centered arcs of the actual widths \(p,q\).
If \(k=k_a\), its convolution is positive semidefinite by its positive
Fourier coefficients. Polarizing the two pairings gives the exact
identity
\[
L_{k_a}(F,G)
=\tfrac12\bigl(L_{k_a}(F,F)+L_{k_a}(G,G)\bigr)
 +\tfrac12\|1_F-1_G\|_{k_a}^2-\tfrac12\|1_{A_p}-1_{A_q}\|_{k_a}^2 .
\tag{ST11}
\]
Here \(\|u\|_{k_a}^2=\langle u,k_a*u\rangle\).
When the widths match the last term vanishes. One can then reserve
the cross-radial pair's angular loss to pay two actual self costs,
one in each radial row. The slices can have unrelated angular shapes.

For \(p,q\le 1/2\), the width-debit term for unequal widths is bounded by
\[
\|1_{A_p}-1_{A_q}\|_{k_a}^2
 \le \frac{|p-q|^2}{2}\bigl(e^a+e^{a\cos(2\pi\min(p,q))}\bigr).
\]
Indeed, the difference of the centered arcs consists of two strips of
length \(|p-q|/2\). The minimum circular distance between opposite strips
is \(\min(p,q)\). The calculation below uses only equal widths.

Use the equal-pair radial profile \(p(t)=(x(t),(1-x(t))/2,(1-x(t))/2)\)
with \(0\le x(t)\le 1/2\), and define the radial quantities
\(a(t,s)=2\rho\sqrt{ts}/d\), \(K=2\rho/d^2\),
\(d=1-\rho^2\) and \(d\mu(t)=\sqrt t\,e^{-t/d}\,dt\).
The radial prefactor for the angular loss at concentration \(a\) is
\(K\,d\mu(t)d\mu(s)/a\). Choose a symmetric measurable reserve set of
radial pairs with \(x(t)=x(s)\). Choose a disjoint symmetric set of
pairs for (ST10). In the formulas for demands, keep only the oriented
copy \(\Gamma_t=\{s:x(t)>x(s),\ (t,s)\text{ uses (ST10)}\}\), counting
it twice. It is also valid to allocate fractions of each pair's angular
loss using coefficients in \([0,1]\).

In each radial row, define
\(h_i(t)=\min(p_i(t),1-p_i(t))\),
\(Q_i(t;v)=G_{F_{t,i}}(v)/\min(v,h_i(t))^2\) when \(h_i(t)>0\).
A constant cell has zero self loss and its demand can be discarded
if zero. By (ST1), \(Q_i(t;\cdot)\) is nonnegative and nonincreasing.
The symmetric reserve yields
\[
 dR_{t,i}(v)=K\,w_1(v)\min(v,h_i(t))^2
      \left(\int_{\text{partners reserved for }t}
          e^{a(t,s)\cos(2\pi v)}\,d\mu(s)\right)\,dv .
\]
This follows from (ST11). The two self terms each have weight \(1/2\)
and their integrations agree by symmetry.
For (ST10), write \(\widetilde C=C_\eta/a\), \(\widetilde A=A/a\).
Its signed demand measures on the same row are
\[
\begin{aligned}
D_{t,1}&=2K\int_{\Gamma_t}
       \widetilde C\ell^2\delta_{2\ell}\,d\mu(s),\\
D_{t,2}=D_{t,3}&=2K\int_{\Gamma_t}
  \left[\widetilde A(\ell+v)1_{[\eta,h-\ell]}(v)\,dv
              -\widetilde C\ell^2\delta_{2\ell}\right]d\mu(s).
\end{aligned}
\tag{ST12}
\]
Here \(\delta_z\) denotes unit point mass at angle \(z\).
The negative atom is the positive same-slice spectator term from (ST10)
and is retained. The overall same-slice contribution is
\(2\sum_i\int\int Q_i(t;v)(dR_{t,i}-dD_{t,i})(v)\,d\mu(t)\).
The separate positive anchor is \(2K\int\int_{\Gamma_t}
\widetilde C\ell^2\,d\mu(s)d\mu(t)\).

Let \(H_{t,i}(z)=\int_0^z w_1(v)\min(v,h_i(t))^2\,dv\).
It suffices to find nonnegative measurable row coefficients \(\gamma_i\)
satisfying the following prefix comparisons for all \(z\in[0,1/2]\):
\[
 (D_{t,i}-R_{t,i})([0,z])\le \gamma_i(t)H_{t,i}(z).
\tag{ST13}
\]
The same-slice debit after the reserve is then at most
\(\sum_i\int\gamma_i(t)\Delta_1(F_{t,i},F_{t,i})\,d\mu(t)\).
To see this, integrate the signed measure
\(\gamma_i\,dH_{t,i}+dR_{t,i}-dD_{t,i}\) against the nonnegative
nonincreasing function \(Q_i\). Its integrals against prefix
indicators are nonnegative by (ST13). Prefixes that exclude the
upper endpoint follow by a left limit. Integrating a layer-cake
representation proves the result for bounded \(Q_i\), then truncation
and dominated convergence handle unbounded \(Q_i\) when the positive
and negative parts have finite integrals. These integrals are finite
for the bounded radial windows and positive angle cutoffs in the
example below. Near zero \(G_F(v)=O(v)\), so in particular the self
reservoir and first-mode measure are integrable against \(Q_i\).

The remaining first-mode comparison keeps the two equal-pair Gram
coordinates simultaneously. At each radius put
\(\beta=\sin(\pi(1-x)/2)/\pi\). In the basis of the centered label
plane that diagonalizes spectator exchange, the symmetrized Gram
has entries \(6\beta^2 u,2\beta^2 v\), with
\[
    0\le u\le\sin^2(\pi x/2),\qquad 0\le v\le1-u.
\]
The leading-label squared first moment is \(4\beta^2u\), and the sum
of spectator squared first moments is \(2\beta^2(u+v)\).
Spectator exchange keeps the objective and the same-slice charge:
\(\gamma_2=\gamma_3\) in (ST12). The
[equal-pair cap comparison](THREE_CELL_EQUAL_PAIR_ANGULAR_MOMENTS.md)
therefore applies with an additional affine term in \(u,v\) from
(ST13). A tangent to each geometric mean
\(\sqrt{u(t)u(s)}\) or \(\sqrt{v(t)v(s)}\) leaves an affine objective
on the displayed polygon. This also applies before radial averaging.
It consumes the same label widths, first moments, and actual self
shape throughout.

For a directed replay, it is useful that \(\widetilde W=W_\eta/a\)
is an average of \(e^{a\zeta}\), \(\zeta\in[-1,1]\), under a fixed
positive measure. Likewise \(A(a,z)/a^2\) is a positive exponential
mixture. In fact (ST6) gives
\[
\frac{A(a,z)}{a}=\frac1M
 \int_{u<z<v}
    \bigl(e^{a\cos(2\pi u)}-e^{a\cos(2\pi v)}\bigr)\,d\mu_{\rm ang}(u)
                                                   d\mu_{\rm ang}(v),
\tag{ST14}
\]
where \(d\mu_{\rm ang}=b\,w_1\,ds\) on \([y,1/2]\) and
\(M=\int d\mu_{\rm ang}\).
Write this exponential difference as
\(a(\zeta_1-\zeta_2)\int_0^1e^{a[(1-\theta)\zeta_2+\theta\zeta_1]}\,d\theta\).
Then \(C_\eta/a^2\) and the integrated demand
\(\int_\eta^{\min(z,h-\ell)}A(\ell+s)\,ds/a^2\) are also positive
exponential mixtures. For any one of these normalized mixtures,
changing the center concentration by at most \(\delta\) changes the
function by multiplicative factors within \(e^{\pm\delta}\).
The actual demand \(\widetilde A=A/a\) and anchor \(\widetilde C=C/a\)
have the extra factor \(a\). Signed radial integration can use both
positive and negative Taylor coefficients of these mixtures before
taking the row maximum in (ST13).

### Numerical threshold test for the equal-width reserve

On the exact .995 fixture, a sampled calculation uses two radial
quadrature nodes per annulus, reserves the pairs with exactly equal
widths, and uses (ST10) on \(\ell>.022,\ a<32\), with
\(\eta=.024(h-\ell)\). It compares positive shape demands at
right angular cell endpoints with the previous reservoir and
favorable-atom prefixes. At these quadrature nodes and with sampled
angular integrals, the matched shared cap gives a loss of approximately
\(7.77060\cdot10^{-5}\) before the adaptive extension. For each radial
row, an additional subset of the smaller-drift pairs can enter (ST10)
through convex interpolation with the weaker extraction. The sampled
test accepts such an interpolation only if its scalar anchor exceeds
the added worst-case first-moment charges and its first-mode extraction
coefficient increases. This accepts 83 of 316 radial nodes and yields
\(8.14430\cdot10^{-5}\), after approximately \(3.20530\cdot10^{-6}\)
in the optimized tangent debit. The angle sample is
\(v_j=(j/344)^{3/2}/2\) for \(0\le j\le344\).
Neither calculation provides directed angular quadrature or a bound
valid throughout the radial panels. The sampled gain crossing leaves
a plausible but uncertified margin.

An independent upper bound for the aligned excess on this same
fixture is \(7.60323458\cdot10^{-5}\) with directed rounding.
The [checker](check_three_cell_aligned_gain_upper_995.py) sums the positive
polar head through degree 4100 and angular frequency 240. For each
retained degree its first omitted coefficient bounds the omitted
angular mass by Parseval and Jensen. This works for independently
aligned indicators because their total squared norm on every circle is
one. The remaining degree tail is bounded by \((1+\rho)\rho^{4101}\).
The resulting total tail charge is below \(2.742\cdot10^{-9}\).


An integrated radial comparison reduces the range loss in the
shape budget. For \(f(a)=a\int e^{a\zeta}\,d\lambda(\zeta)\)
with a positive measure on \([-1,1]\), use the conditional mean
\(a_0>0\). On the support of \(a\),
\[
 \left|\mathbb E f(a)-f(a_0)\right|
 \le \frac{\operatorname{Var}(a)}{2a_0}
       (2+a_{\max})e^{\sup|a-a_0|}f(a_0).
\]
This follows from the second derivative and cancellation of the
centered linear term. The reserve integrand is an exponential
of a linear function of the target \(\sqrt s\), so Jensen gives
a lower bound at its conditional mean. Its dependence on the
source \(\sqrt t\) is convex as well and permits a lower tangent.
The signed demand and the reserve can therefore be compared
without paying independent second-derivative range errors on
both sides.

On six radial subpanels per annulus, a floating calculation
using this variance expense and source chord comparison for
the shape budget gave \(7.43797\cdot10^{-5}\) after the adaptive
extension. The first-moment row coefficients in that calculation
still use separate radial ranges. Replacing those coefficients
by nominal values at the conditional means, with no bound for
their radial variation, gives \(7.61069\cdot10^{-5}\) even
before that extension. The measured remaining loss is in the
signed first-moment row comparison. Neither calculation
certifies the fixture.
