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

## Exact exclusion of the .995 equal-pair fixture

Let \(A\) be any ordinary measurable three-cell planar Gaussian
partition with circular widths given by the exact
[158-annulus fixture](three_cell_signed_two_mode_no_go_995.json)
in the listed label order. At \(\rho=199/200\),
\[
  S_\rho(T)-S_\rho(A)>\frac{483}{10^9}.
\tag{ST15}
\]
The lower comparison below charges the complete angular loss of this
profile down to a directed lower bound above \(76523/10^9\).
The directed aligned-gain upper check gives
\(S_\rho(\mathrm{aligned})-S_\rho(T)<7604/10^8\).
These apply to the same complete radial law. The lower comparison
discards nonnegative contributions from pairs of radii outside its
finite computation. This theorem concerns the stated radial law at
one correlation. The earlier sampled crossing supplies price proposals
and the certificate recomputes all support and error estimates.

The [directed checker](check_three_cell_equal_width_reserve_995.py)
uses [exact tangents and fractions](three_cell_equal_width_reserve_995.json)
and [angular primitives](three_cell_equal_width_reserve_primitives.py).
The companion [aligned-gain checker](check_three_cell_aligned_gain_upper_995.py)
bounds the excess of the independent aligned objective.

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_equal_width_reserve_995.py --angles 192 --jobs 10
.venv/bin/python -Bu research/plurality-stability/check_three_cell_aligned_gain_upper_995.py
~~~

The complete 882-row directed sum has ideal contribution greater than
\(8.09762287922924538\cdot10^{-5}\), tangent debit below
\(4.19918021246407961\cdot10^{-6}\), and signed row debit below
\(2.53816446524810940\cdot10^{-7}\). Its computed lower endpoint
exceeds \(7.65232321333035632\cdot10^{-5}\).
The radial integral uses ordered pairs. In a reserved symmetric pair,
each self term receives half the cross contribution. In an anchored
pair, its two ordered copies give a factor two on the scalar anchor
and the same-slice demand at the single narrower-spectator row.
Within that row, the first label has one shape debit and each of the
two spectators has the same shape debit. These factors give the
two coefficients in the common first-head cost below.

### Angular domain

Write \(e_a(z)=e^{a\cos(2\pi z)}\). For the quantities of ST6/ST10 let
\(y=\ell+\eta\) and define
\[
B=\eta(1+\cos(2\pi y))+(h-y)
       +(\sin(2\pi h)-\sin(2\pi y))/(2\pi).
\]
Integrating by parts shows
\[
W_\eta=\frac{\eta e_a(y)+\int_y^h e_a(s)\,ds -(h-\ell)e^{-a}}{B}.
\]
For \(q\ge\eta\) let \(z=\ell+\min(q,h-\ell)\) and
\[
P(a,q)=\int_\eta^{\min(q,h-\ell)} A(\ell+s)\,ds .
\]
Then
\[
P(a,q)= (z-y)\eta e_a(y)
  +\int_y^z(z+\ell-2v)e_a(v)\,dv
  -W_\eta\left[(z-y)\eta\cos(2\pi y)
               +\int_y^z(z+\ell-2v)\cos(2\pi v)\,dv\right].
\]
The cosine integrals are elementary antiderivatives. The two remaining
primitive integrals (plain and multiplied by \(v\)) are bounded by
composite two-node Gauss quadrature. On \([m,m+\delta]\) its error is
\(\delta^5\sup |f^{(4)}|/4320\). For shifted
\(f(v)=e^{a(\cos(2\pi v)-\cos(2\pi y))}\),
\[
\sup |f^{(4)}|\le (2\pi)^4
  (a+7a^2+6a^3+a^4)e^{a(\cos(2\pi m)-\cos(2\pi y))}
\]
since cosine decreases on the half-circle. Leibniz gives the
corresponding bounds for \(vf(v)\), \(\cos(2\pi v)f(v)\), and
\(v\cos(2\pi v)f(v)\). No floating-point angular fit is used in the replay.

For the self reservoir use \(b_q=\min(z,q)\) and exact identity
\[
\int_0^z \min(v,q)^2 w_1(v)e_a(v)\,dv
 = \frac{2\int_0^{b_q}v e_a(v)\,dv-b_q^2 e_a(z)}a .
\]
Its derivative in \(a\) is obtained from the two cosine-weighted
primitives. The first-mode measure has elementary prefix
\[
H(z)= -b_q^2\cos(2\pi z)
       +\frac{b_q\sin(2\pi b_q)}{\pi}
       +\frac{\cos(2\pi b_q)-1}{2\pi^2}.
\]
The mesh \(z_j=j^2/(2\cdot192^2)\) is rational. On each cell charge the
positive demands at its right endpoint, while crediting the reserve
and the favorable spectator atom only at its left endpoint. Divide
by \(H\) at the left endpoint. The actual demands vanish on the
first cell from zero.

### Common Gamma row and signed radial enclosure

The radial weight is \(d\mu(t)=\sqrt t\,e^{-t/d}dt\) with
\(d=1-\rho^2\). Split each original survival interval into six equal
length intervals in survival coordinates. Truncate only the paired
angular lower computation past the last interval wholly above survival
\(17/125\), since each omitted pair loss is nonnegative. The aligned
gain upper uses the complete original law. The active lower comparison
has 882 subpanels. For each panel compute exactly the three integrals
\(\int d\mu,\int\sqrt t\,d\mu,\int t\,d\mu\) by the incomplete-Gamma
recurrence. Let \(r_I\) and \(v_I\) be the mean and variance of \(\sqrt
t\) under this restricted measure.

For any normalized angular exponential mixture
\(\Psi(a)=\int e^{a\zeta}\,d\lambda(\zeta)\) with positive measure
supported on \([-1,1]\), let \(a_0\) be the conditional mean of \(a\),
\(V\) its conditional variance, and \(|a-a_0|\le e\). Jensen and
Taylor give
\[
0\le\mathbb E\Psi(a)-\Psi(a_0)
  \le \frac12 V e^e\,\Psi(a_0).
\]
For \(f(a)=a\Psi(a)\) instead, the two-sided relative bound is
\(\frac12 V(2+a_{\max})e^e/a_0\), because the second derivative of
\(a e^{a\zeta}\) is \((2\zeta+a\zeta^2)e^{a\zeta}\). This applies to
\(C_\eta/a\), \(P(a,q)/a\) by ST14. For a fixed source radius \(r\),
\(a_0=(2\rho/d)r r_J\) and \(V=(2\rho r/d)^2v_J\).
For a full pair of panels, the conditional mean and variance of the
product use independence under the product of \(\mu_I\) and \(\mu_J\).

For each source row, condition the target first. The reserve integrand
is convex in source \(\sqrt t\), so use its single tangent at \(r_I\).
Bound the signed demand at both source endpoints with the target
mean and variance. Count the favorable spectator atom with the
opposite endpoint direction. An upper absolute curvature bound for
the resulting signed demand gives the interval upper via chord plus
\((\sqrt{T_{\max}}-\sqrt{T_{\min}})^2/8\) times curvature.
The angular first-head comparison instead needs a row lower. Its
directed chord lower only needs upper second derivatives of the
signed sum. Thus each term whose first-head coefficient is negative
and whose shared kernel is convex contributes zero to that curvature
budget.

The split certificate assigns equal widths entirely to the
nonnegative self reserve. On unequal widths it uses ST10 with any
chosen fraction in \([0,1]\) and pays the remaining fraction by the
prior BS3 two-mode extraction. In the stored price proposal all base
pairs satisfy \(\ell>11/500,a_{\max}<32\). Additional row-specific
fractions are selected by fixed cutoffs and are read as exact rationals.

### The exact affine cost in the common first head

Let \(u(t),v(t)\) be the two symmetrized Gram variables in ST13;
\(u_c=\sin^2(\pi x(t)/2)\), \(v_c=1-u_c\). Use fixed positive rational
numbers \(\sigma_t,\tau_t\) to make tangents for the geometric means:
\[
\sqrt{u(t)u(s)}
\le\frac12\left(\frac{\sigma_s}{\sigma_t}u(t)
               +\frac{\sigma_t}{\sigma_s}u(s)\right)
\]
and similarly with \(\tau\) for \(v\). The leading zero-width variable
is exactly zero and no reciprocal of its \(\sigma\) is used. Compute
the nonnegative defect of each tangent at the common cap analytically,
and integrate this defect upward using the preceding kernel bound.

Let \(P,Q\) be the two nonnegative first-head coefficients for the
leading label and a spectator, after removing reserved pairs and
including the Gaussian radial factor. The coefficient matrices of
the geometric means of \(u,v\) are
\(2\beta_t\beta_s(2P+Q)\) and \(2\beta_t\beta_s Q\).
After paying the exact shape charges \(\gamma_1,\gamma_2=\gamma_3\),
the two needed signed row coefficients are \(B=d_v\) and
\(D=d_u-d_v\). Their shape debits are \(2\beta_t^2\gamma_2\) and
\(4\beta_t^2\gamma_1\) respectively. The signed first-head rows
therefore keep the same reference for both labels. If \(B_-,D_-\)
are directed lower bounds on those coefficients through the source
panel, the maximum affine excess over the cap is bounded by
\[
\max\{0,-B_-(1-u_c), -D_-u_c, -B_--D_-u_c\}.
\]
This follows either by evaluating the four vertices or using
\(u-u_c\le0\) and \(1-u-v\ge0\). Add the integrated ideal trial cap
deficit and the positive scalar anchor. Subtract the tangent defect
and the maximum affine excess. The resulting bound is valid for
all measurable angular assignments having exactly this radial profile.
Using a fixed positive set of rational tangents makes the calculation
independent of how they were fitted.

### Optional pre-cutoff term

The discarded covariance layer \(s<y\) has weights
\((\varphi_a(s)-W_\eta)w_1(s)\ge0\). For each \(s\le\ell\), (ST8)
at \(s\) gives the same common spectator lower, namely
\(s^2/2+(G_{F_2}(2s)+G_{F_3}(2s)-G_{F_1}(2s))/4\).
Thus the anchored drive can also add
\[
E_{\rm pre}
 = \int_0^\ell s^2 w_1(s)(\varphi_a(s)-W_\eta)\,ds ,
\]
accompanied by the signed row demand equal to the pushforward of
\(s^2w_1(s)(\varphi_a(s)-W_\eta)1_{[0,\ell]}ds\) by \(s\mapsto2s\)
for the core and its negative for each spectator. This uses a part
of the angular layer that ST10 discarded. The ideal added pressure
on the fixture is about \(2.67\cdot10^{-6}\) in floating-point
quadrature. With the present reserve, bounding the additional
simultaneous core debit spoils the tested margin. The directed
replay omits this term completely.

## Width-direction chords and the full affine segment of two adverse profiles

Let \(p^0,p^1\) be the two balanced equal-pair circular width laws stored
with the \(0.9613\) and \(0.963\) finite-amplitude obstructions. For each
\(0\le \lambda\le1\), use the same physical pair of radial laws and put
\(p^\lambda=(1-\lambda)p^0+\lambda p^1\).
The widths have the form \(p^\lambda=(x^\lambda,(1-x^\lambda)/2,
(1-x^\lambda)/2)\) with one fixed distinguished label.
For every \(\rho\in[.95,.98]\) and every ordinary planar realization
\(A\) of any of these width laws, the checker proves
\[
  S_\rho(T)-S_\rho(A)>1.45\cdot10^{-7}.
\]
The two endpoint profiles have radial label \(L^1\) distance between
\(0.00329\) and \(0.00330\). The theorem controls the entire affine
segment, at every correlation in the band.

### A width-direction interpolation bound

With angles measured in turns, use the centered arc pairing
\[
 J_a(p,q)=\int_{-p/2}^{p/2}\!\!\int_{-q/2}^{q/2}
                   k_a(\theta-\phi)\,d\phi\,d\theta,\qquad
 k_a(s)=e^{a\cos(2\pi s)} .
\]
This pairing defines the independently aligned objective when integrated
against the radial Mehler factor for each label. For affine changes
in \(p,q\) with velocities \(h_p,h_q\), differentiating the endpoints
gives
\[
 \frac{d^2}{d\lambda^2}J_a
 =\tfrac12 k_a((p+q)/2)(h_p+h_q)^2
     -\tfrac12 k_a((p-q)/2)(h_p-h_q)^2 .
\tag{ST16}
\]
The formula extends by continuity to zero or full widths, with
one-sided derivatives where appropriate. At a fixed correlation put
\(a=2\rho\sqrt{ts}/d,\ d=1-\rho^2\), and set
\[
 E_\rho(h)=\frac1d\iint
    e^{-(t+s)/d+a}|h(t)-h(s)|^2\,dt\,ds .
\]
Here \(h\) can be scalar or vector. In the equal-pair application the
full width velocity is \((h,-h/2,-h/2)\), so (ST16) implies
\[
  \frac{d^2}{d\lambda^2}U_\rho(x_\lambda)
       \ge-\tfrac34 E_\rho(h),\qquad h=\partial_\lambda x_\lambda ,
\]
where \(U_\rho\) is the aligned objective. The angular derivative
is integrable because the bounding radial kernel has density
\(d^{-1}e^{-(t+s)/(1+\rho)}
e^{-\rho(\sqrt t-\sqrt s)^2/d}\), and the width velocities are bounded.
Equivalently, \(U_\rho+(3/8)E_\rho\) is convex on these scalar width
profiles. If \(x=\sum_a\omega_a x^a\) is an arbitrary finite convex
combination of such profiles, convexity and the quadratic identity
therefore give
\[
 U_\rho(x)\le \sum_a\omega_a U_\rho(x^a)
             +\tfrac38\sum_a\omega_a E_\rho(x^a-x) .
\tag{ST17}
\]
For general width vectors the same proof gives coefficient \(1/4\)
in place of \(3/8\) with vector-valued \(E_\rho\). This estimate uses
the radial oscillation of the perturbation, and has zero debit on
constant changes in widths. In the present application it suffices to
charge \(M(\Delta\lambda)^2/8\) when the lower bound on
\(U_\rho''\) is \(-M\).

For piecewise constant velocities \(h_i\) on radial cells \(I_i\), the
following explicit bound is uniform on \(\rho\in[l,r]\):
\[
 E_\rho(h)\le \frac{1}{1-r^2}\sum_{i,j}
   (h_i-h_j)^2 e^{-l\,\operatorname{dist}(\sqrt{I_i},\sqrt{I_j})^2/(1-l^2)}
   \left(\int_{I_i}e^{-t/(1+r)}\,dt\right)
   \left(\int_{I_j}e^{-s/(1+r)}\,ds\right) .
\tag{ST18}
\]
The proof uses the displayed kernel density and bounds its three
positive factors independently. The tail cells have explicit
exponential integrals. In particular, (ST18) retains all interactions
with the tail, including those with an unbounded interval.

### A common measured angular reserve throughout each width segment

Use the equal-pair first-mode comparison EP1–EP5 on a common separable
portion of the pair kernel. For \(p_i(t)\le1/2\), GAC29 gives the
uniform coefficient \(K_0=8/3\), and the rank-one Gaussian angular
kernel on the right endpoint \(r\) has Gamma scale
\(\sigma=(1-r^2)/(1+2r/3)\).
For a width tile \([\lambda_0,\lambda_1]\), the endpoint minima on
each annulus give lower bounds for
\(\beta\sin\theta=\sin(\pi x)/(2\pi)\), and upper bounds for
\(\beta\cos\theta=\cos^2(\pi x/2)/\pi\), where
\(\beta=\cos(\pi x/2)/\pi\), \(\theta=\pi x/2\).
Consequently the EP5 inequality for the common Gamma measure can be
checked uniformly throughout the tile. The same shared angular
penalty then equals the integral of
\(4\beta_i\beta_j\sin^2(\pi(x_i-x_j)/4)\).
For each paired annulus this function is bounded below using the
maximal endpoint widths for the positive \(\beta_i,\beta_j\).
When the two endpoint signed differences have the same strict sign,
their smaller absolute value gives the common lower bound for
\(|x_i-x_j|\). All other pairs can be dropped.

On the rest of the kernel use EP2 with the sharper GAC29 coefficients
for the interval of widths on each paired annulus. When arithmetic
does not determine the branch of EP2, take the lower of the two loss
formulas. Subtract the allocated common Gamma product from the lower
pair coefficient before multiplying by this loss. The real residual
is nonnegative because the common kernel is a pointwise lower kernel
at every width pair. The floor uses zero whenever subtraction gives a
negative lower enclosure. Both the allocated and residual pieces
describe the same angular moments of ordinary realizations.

Transport this complete angular floor from \(r\) to \([l,r]\) with
the factor
\[
 (l/r)\left(\frac{1-r^2}{1-l^2}\right)^2 .
\]
With the interval width coefficients held fixed, the radial and
angular exponential factors both decrease as correlation increases.
The prefactor in the pair density is increasing. Hence the lower
transport follows at once and uses no rate-specific refitting.

### Complete verification

The common radial refinement of the two exact laws has 140 annuli.
The checker uses 585 directed polar heads and 40 angular floors. It
covers eight width tiles and the rate bands with endpoints
\(.95,.96,.97,.975,.9775,.98\). It evaluates the positive polar head
and omitted-frequency bound at every width vertex and rate node.
Each width chord on such a node pays the one-sided second derivative
in (ST18). The rate interpolation uses the relative noise variable
\(u=\sqrt{1-\rho^2}/\rho\) and the existing curvature estimate in
[the fixed-width angular band proof](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#a-continuous-comparison-of-the-two-stored-adverse-width-profiles).
The \(L^1,L^2\) terms in that estimate are convex in the width laws
and their maxima are bounded at the two width endpoints. The
positive spectral cutoff increases with the right endpoint of the
rate tile. The code sets it above \(3r^2/(1-r^2)\), so every degree
beyond it contributes a nonpositive curvature term.
The certified angular lower contribution is constant on each
rate-width tile. Multiplication by \(u\) makes that contribution
linear in the rate chord variable, preserving the curvature bound.

The resulting lower bound holds for every measurable ordinary
realization of the specified profiles. At the top rate \(0.98\), the entire family has independently aligned
excess above \(3.94\cdot10^{-6}\). The checker verifies this by the
opposite one-sided chord from (ST16). It bounds the positive Hessian
term with \((h_i+h_j)^2\) in (ST18), now also including the diagonal
pairs, and uses the lower polar heads at all width vertices.
The resulting lower endpoint is \(3.94362548957\cdot10^{-6}\).
The weakest ordinary deficit bound is \(1.45289642651\cdot10^{-7}\)
on the first width tile and the last rate band. It does not assert
that all other profiles are suboptimal on that rate band.

[Directed checker](check_three_cell_angular_profile_family.py)
· [The two exact endpoint width laws](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md).

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_angular_profile_family.py --jobs 6
~~~

### Endpoint diagnosis at .9825

The exact polar heads at 17 equally spaced width parameters have
aligned excess upper endpoints ranging from \(5.03488\cdot10^{-6}\)
to \(8.22704\cdot10^{-6}\) at \(.9825\). The coarser floor
transported across \([.980,.9825]\) on eight width tiles yields
a minimum tested endpoint reserve of about \(-8.9343\cdot10^{-7}\)
after the width chord debit. On \([.98125,.9825]\), eight width tiles
give about \(-1.8232\cdot10^{-7}\) and sixteen give a positive
endpoint reserve above \(1.33\cdot10^{-7}\). At the single rate
\(.9825\), sixteen width tiles and the untransported angular kernel
give a directed uniform reserve above \(9.30\cdot10^{-7}\).
These endpoint comparisons locate the losses from widening the rate
and width tiles. The rate-chord check above stops at \(.980\).

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_angular_profile_family.py --edge-9825
~~~

## First-harmonic interpolation and a two-dimensional width family

Let \(\Gamma(x,y)\) be the equal-pair gap in (EP2), namely the
aligned first angular pairing minus the sharp ordinary two-circle
upper bound, with distinguished widths \(x,y\).
Then
\[
  (x,y)\longmapsto\Gamma(x,y)-(x-y)^2
    \quad\text{is concave on }[0,2/5]^2.
\tag{ST19}
\]
The same result with coefficient \(3/4\) in front of \((x-y)^2\)
holds on \([0,9/25]^2\).

### The angular Hessian

Use \(\theta=\pi x/2,\ \phi=\pi y/2,\ S=\theta+\phi,\ D=\phi-\theta\).
On the unsaturated branch of EP2, the gap is
\[
   \Gamma(x,y)=\frac{(\cos S+\cos D)(1-\cos D)}{\pi^2}.
\]
Its Hessian in \(S,D\), before division by \(\pi^2\), has entries
\[
  H_{SS}=-\cos S(1-\cos D),\quad
  H_{SD}=-\sin S\sin D,\quad
  H_{DD}=2\cos(2D)-(1-\cos S)\cos D .
\]
When \(D\ne0\), complete the square in the \(S\) direction to bound
the directional curvature of \(\Gamma\), for \((x',y')=(h,k)\),
above by
\[
  \frac12\left(1+\frac{\sin^2 S}{\cos S}\right)(h-k)^2.
\]
Use \(\sin^2 D=(1-\cos D)(1+\cos D)\) and \(\cos D\ge0\).
At \(D=0\) the mixed and \(S\) terms vanish and the same bound holds
directly. If \(x,y\le x_*\), the coefficient is at most
\((1+1/\cos(\pi x_*)-\cos(\pi x_*))/2\), below \(2\) for \(x_*=2/5\)
and below \(3/2\) for \(x_*=9/25\). This argument also applies on
the entire two-width cube to the explicit consecutive-cap loss
\(4\beta_x\beta_y\sin^2(\pi(x-y)/4)\), including points where that loss
is larger than the optimized EP2 gap.

On the saturated branch, order \(\theta\le\phi\) and set
\(R=(1+8\sin^2\theta)^{1/2}\), \(C_0=\cos\theta\cos\phi\).
The gap is \(2F/\pi^2\), with
\[
  F=C_0(1-R)+\tfrac12\sin(2\theta)\sin(2\phi).
\]
Here \(R'=8\sin\theta\cos\theta/R\) and
\(R''=(8\cos(2\theta)-(R')^2)/R\). Write \(A,B,C\) for the
\(\theta\theta,\theta\phi,\phi\phi\) entries of the Hessian of \(F\).
With \(D_0=2\sin(2\theta)\sin(2\phi)\), they are
\[
\begin{aligned}
 A&=C_0(R-1-R'')+2\sin\theta\cos\phi\,R'-D_0,\\
 B&=\sin\theta\sin\phi(1-R)+\cos\theta\sin\phi\,R'
      +2\cos(2\theta)\cos(2\phi),\\
 C&=C_0(R-1)-D_0.
\end{aligned}
\]
The \(S,D\) entries are \((A+2B+C)/4,\ (C-A)/4,\ (A-2B+C)/4\).
The [directed Hessian checker](check_three_cell_ep2_dirichlet_curvature.py)
covers \(x,y\in[0,2/5]\) by dyadic subdivision. It drops a box only
when the upper endpoint of \(\tan\phi\) is strictly below the
lower endpoint of \(3\tan\theta\). All remaining boxes satisfy
\(F_{SS}<0\) and
\((-F_{SS})(3/2-F_{DD})-F_{SD}^2>0\). There are 200 terminal boxes,
of which 155 check the Hessian, and the weakest determinant lower
bound exceeds \(0.000301\).
Completing a square, and restoring the \(2/\pi^2\) factor, shows
\(\Gamma''(h,k)\le 3(h-k)^2/4\) on this branch.
The optimizers in (EP2) match with equal first derivatives on
\(\tan\phi=3\tan\theta\), since the constrained angular optimizer
has vanishing derivative in its second phase at the switch.
The two curvature bounds thus give (ST19) by integration along
a line. The cap formula is symmetric across \(x=y\); the only
point where a saturated branch touches this diagonal is the origin,
where the gaps and first derivatives have continuous limits.

### Convex mixtures with a fixed angular allocation

Let \(W\ge0\) be a common first-harmonic kernel lower allocation
for a family of width profiles, as a density in \(dt\,ds\).
Define \(L_W(x)\) to be the integral of the EP2 gap against \(W\),
or the integral of the consecutive-cap loss where a joint EP5
certificate applies. Positive allocations of both types can be
added without spending the same kernel twice.
Write
\[
   E_W(h)=\iint W(t,s)(h(t)-h(s))^2\,dt\,ds.
\]
Then (ST19) and (ST17) show that for
\(x=\sum_a\omega_a x^a\), any ordinary realization satisfies
\[
 S_\rho(A)\le
 \sum_a\omega_a\bigl(U_\rho(x^a)-L_W(x^a)\bigr)
  +\sum_a\omega_a
       \left[\frac38 E_\rho(x^a-x)+\frac{C_*}{2}E_W(x^a-x)\right],
\tag{ST20}
\]
where \(C_*=2\), or \(3/2\) on the smaller cube.
Both chord debits depend on the differences of the radial width
directions. The exact quadratic variance identity rewrites their
weighted sums as sums over pairs of vertices with coefficients
\(\omega_a\omega_b\) for \(a<b\).
For a specific profile cell, the signed Hessian in (ST16) can give
a sharper matrix in place of its Dirichlet bound.

### Smooth physical width directions

Put \(h(t)=g(\sqrt t)\) for a locally absolutely continuous \(g\).
For \(D=(1-\rho)(2+\rho)\) and \(d=1-\rho^2\), the width-direction
form satisfies
\[
  E_\rho(h)\le
  \frac{2\sqrt\pi D^{3/2}}{d}
       \int_0^\infty \left(x^2+\frac D8\right)|g'(x)|^2
                                    e^{-\rho x^2}\,dx .
\tag{ST21}
\]
The assertion is for finite right-hand side. With physical radial
midpoint \(m=(\sqrt t+\sqrt s)/2\) and difference
\(z=\sqrt t-\sqrt s\), the radial density including the Jacobian
is
\[
 \frac4d\left(m^2-\frac{z^2}{4}\right)
   e^{-2m^2/(1+\rho)-z^2/(2(1-\rho))},\qquad m\ge|z|/2 .
\]
Use Cauchy–Schwarz on the interval between \(m-z/2\) and \(m+z/2\).
For any point \(x\) of this interval,
\[
 m^2\ge(1-\epsilon)x^2-(1/\epsilon-1)z^2/4,\qquad
 \epsilon=(1-\rho)(2+\rho)/2 .
\]
Substitution replaces the exponential by
\(e^{-\rho x^2-z^2/D}\).
Drop the factor \(-z^2/4\) in the prefactor and integrate \(m^2\)
over the enlarged \(m\)-interval \([x-|z|/2,x+|z|/2]\).
This gives \(|z|(x^2+z^2/12)\). The second and fourth Gaussian
moments in \(z\) yield (ST21).
The first-harmonic kernel satisfies \(W/K_\rho^*\le1/e\), where
\(K_\rho^*=d^{-1}e^{-(t+s)/d+a}\) is the upper density in \(E_\rho\).
Indeed the ratio of the extracted kernel to \(K_\rho^*\) is
\(a e^{-(1+K/4)a}\) with \(K\ge0\). The combined debit in (ST20)
has order \(\sqrt{1-\rho}\) for directions with uniformly bounded
right-hand seminorm in (ST21).

A jump at \(T>0\) has a different limit. For
\(h=1_{\{t\ge T\}}\), the squared width difference equals one
when the midpoint \(m\) lies within \(|z|/2\) of \(\sqrt T\),
subject to \(m\ge|z|/2\). Rescale \(z\) and \(m-\sqrt T\)
by \(\sqrt{1-\rho}\) in the displayed density. Dominated
convergence gives \(E_\rho(h)\to 4T e^{-T}\). For finitely many
distinct jump locations \(T_i>0\) and jump sizes \(\delta_i\),
the limit is \(4\sum_i T_i e^{-T_i}\delta_i^2\). Terms involving
more than one jump have Gaussian tails in the rescaled difference
variable. Subtracting a constant to enforce balance leaves
the form unchanged.

## Exclusion of the full triangle of three explicit radial laws

Use the full convex hull of the two exact
[earlier aligned obstructions](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md)
and the [exact .995 radial law](three_cell_signed_two_mode_no_go_995.json).
The distinguished width is
\[
 x=(1-v)((1-u)x^0+ux^1)+v x^2,\qquad 0\le u,v\le1 .
\]
The exact width directions are independent and the first and third
profiles have radial label \(L^1\) distance between \(0.03307\)
and \(0.03308\). For all profiles in the triangle, all ordinary
planar angular realizations, and every
\(\rho\in[783/800,393/400]=[.97875,.9825]\), the directed proof gives
\[
  S_\rho(T)-S_\rho(A) > 3.69\cdot10^{-7}.
\tag{ST22}
\]

The three laws have a common refinement into 287 annuli.
On each width rectangle, use the four physical profiles at
its corners to bound the width-dependent GAC29 coefficient on
each annular product. For a rate band \([l,r]\), let \(d=1-r^2\),
and let \(\mu_i\) be the annular probabilities for
\(\operatorname{Gamma}(3/2,d)\). With \(t_{i,+}\) the squared radial
coordinate at the upper endpoint of cell \(i\), a nonnegative block
floor at \(r\) on the full extracted harmonic is the product weight
\[
  \frac{\pi r d}{2}\,\mu_i\mu_j
    \exp\left(-\frac{r K_{ij}}{2d}
                   \sqrt{t_{i,+}t_{j,+}}\right).
\]
Use the common Gamma law within each panel, drop diagonal cells
and cells with \(t_{i,+}>10d\), and multiply by the usual
prefactor transport to \([l,r]\).
For the uniform EP5 test, bound the two radial row integrals of
\(\beta\sin\theta\) from below and \(\beta\cos\theta\) from above
using the minimum width in each panel. The maximum width on
the row gives its upper \(\tan\theta\) requirement.
The replay proves EP5 on all active cells. The resulting floor
keeps the complete shared cap loss for this product kernel.

The signed width matrix uses (ST16) on the genuine two-dimensional
parameter plane. In a width rectangle, the extrema of each
\(p_i+p_j\) and \(p_i-p_j\) are attained at its physical vertices.
This bounds the positive Hessian kernel from below using the largest
width sum and the negative kernel from above using the smallest
absolute width difference. For each fixed cosine \(z\), the radial
kernel is
\[
  \frac{1}{1-r^2}
       \exp\left(-q(r,z)(t+s)
                  -\frac{rz}{1-r^2}(\sqrt t-\sqrt s)^2\right),
 \qquad q(r,z)=\frac{1-rz}{1-r^2}.
\]
The derivative of \(q\) has numerator \(2r-z(1+r^2)\).
It changes from negative to positive at most once.
The maximum is at a rate endpoint, and the minimum is either an
endpoint or the value \((1+\sqrt{1-z^2})/2\) at the critical
point. Separation and diameter bounds on the last exponential
leave elementary product integrals, including the unbounded tail.
Thus an upper matrix for the negative Hessian is obtained by
summing the upper negative terms and subtracting the lower
positive terms as rank-one matrices. All three labels contribute.
In the equal-pair scalar basis, the two spectator contributions
have combined factor \(1/2\) relative to a single distinguished
label speed. Off-diagonal radial cells are counted twice,
and the aligned positive term is also retained on diagonal cells.
Add the upper angular Hessian in (ST19), with coefficient \(3/2\),
for the same full-kernel allocation.

For a point in the rectangle, independently choose each of its
two endpoints with probabilities given by its coordinates in
that rectangle. The expectation of the four physical profile
vectors is exactly the desired bilinear physical profile.
Writing \(M\) for the resulting compensating width matrix, the
Jensen debit is half the \(M\)-quadratic variance of that
four-corner distribution. Conditional variance gives the bound
\((H+V)/8\), where \(H\) is the maximum of zero and the two
horizontal-edge \(M\) squares. For \(V\), take the maximum of
zero and the three quadratic Bernstein coefficients of the
\(M\) square of the interpolated vertical edge. This keeps the
mixed entries and applies also when \(M\) is indefinite.
The vertex lower bounds and these shape debits are then joined by
the existing relative rate chord, using convex bounds on the
\(L^1,L^2\) profile factors at the four width corners.

The directed replay uses 775 exact polar heads and 60 rate-width
rectangles. The smallest directed ordinary deficit is above
\(3.6920785630\cdot10^{-7}\). At the rate \(0.9825\) the three
vertices separately have independently aligned excess above
\(5.01\cdot10^{-6}\), from their positive polar heads.
The conclusion concerns this physically specified width triangle.
It supplies a reusable certificate for width families rather than
a uniform bound over all balanced width laws.

[Directed triangle checker](check_three_cell_angular_profile_triangle.py)
· [Two-width first-moment comparison](THREE_CELL_EQUAL_PAIR_ANGULAR_MOMENTS.md)
· [Rate curvature and previous width-family checker](check_three_cell_angular_profile_family.py).

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_ep2_dirichlet_curvature.py
.venv/bin/python -Bu research/plurality-stability/check_three_cell_angular_profile_triangle.py --jobs 8
~~~


## Unequal growing widths and joint angular reserves

Let \(p,q\) be the width vectors of two ordinary circular assignments
\(F,G\). Suppose \(q_2>p_2\) and \(q_3>p_3\) and put
\[
 \ell_j=(q_j-p_j)/2\quad(j=2,3),\qquad b=\ell_2+\ell_3,
 \qquad h_i=\min(p_i,1-p_i).
\]
Choose the two shifts \(+\ell_2 u,-\ell_3 u\), with \(0\le u\le1\).
The overlap of these translates of \(F_2,F_3\) is contained in the
union of their misses against \(G_2,G_3\), because the latter are
disjoint. Average with the reversed shifts. The overlap sum is
\(N_2(bu)+N_3(bu)-N_1(bu)\), with \(N_i(v)=|F_i\setminus(F_i+v)|\).
The two cross arc misses are zero up to their respective \(\ell_j\).
Integration in \(u\) gives
\[
 \frac{G_{F_2,G_2}(\ell_2)}{\ell_2}
 +\frac{G_{F_3,G_3}(\ell_3)}{\ell_3}
 \ \ge A_{\rm bas}
   +\frac{G_{F_2}(b)+G_{F_3}(b)-G_{F_1}(b)}{2b},
 \qquad
 A_{\rm bas}=\frac1{2b}\int_0^b
       [\min(v,h_2)+\min(v,h_3)-\min(v,h_1)]\,dv .
 \tag{ST23}
\]
Here \(b\le1/2\), and \(A_{\rm bas}\ge0\), since
\(h_1\le h_2+h_3\). To see the latter, if every \(p_i\le1/2\),
it is \(p_1\le1-p_1\). If one exceeds \(1/2\), its short width is the
sum of the other two. If \(b\le\min_i h_i\), then \(A_{\rm bas}=b/4\).
The other cases follow from \(\int_0^b\min(v,h)\,dv
=b\min(b,h)-\min(b,h)^2/2\).
When \(b\le\min_i h_i\), the scalar \(b/4\) is attained for consecutive
arcs. Keep fixed the common boundary of the two spectators and
expand each at its boundary with the shrinking label. For a shift
of magnitude at most \(\ell_j\), only the shift towards the fixed
boundary creates a cross miss, of length equal to the shift.
Thus \(G_{F_j,G_j}(\ell_j)/\ell_j=\ell_j/4\) and the self terms are
zero.

Use (ST6) with the retained boundary term (ST9) on each growing label.
For label \(j\) use the cap \(k_j=\min(p_j+q_j,2-p_j-q_j)/2\), a cutoff
\(0<\eta_j<k_j-\ell_j\), and the corresponding \(W_j,A_j,C_j\) from
(ST6) and (ST9). Choose fractions \(u_j\in[0,1]\) of the two label losses
and a nonnegative coefficient \(\alpha\) satisfying
\(\alpha\le2u_j\ell_j C_j\) for each \(j=2,3\). Then
\[
 \begin{split}
 \sum_{j=2,3}u_j L_a(F_j,G_j)\ \ge{}&
    \sum_{j=2,3}u_j W_j\Delta_1(F_j,G_j)+\alpha A_{\rm bas}\\
   &+\frac{\alpha}{2b}\big(G_{F_2}(b)+G_{F_3}(b)-G_{F_1}(b)\big)\\
   &-2\sum_{j=2,3}u_j\int_{\eta_j}^{k_j-\ell_j}
                A_j(\ell_j+v)\,\frac{G_{F_j}(v)}{v^2}\,dv.
 \end{split}
 \tag{ST24}
\]
Indeed the boundary term for label \(j\) is \(2u_jC_jG_{F_j,G_j}(\ell_j)\).
Use \(\alpha/\ell_j\) of its coefficient in (ST23) and discard the
nonnegative balance. The largest common coefficient for these fixed
fractions and cutoffs is \(\min_{j=2,3}2u_j\ell_j C_j\).
With equal drifts, equal cutoffs and \(u_j=1\), this reduces to (ST10)
in its stated short-width range. If a growth width is zero or an
individual transport interval degenerates, the bound with \(\alpha=0\)
runs only the nondegenerate individual comparisons. Constant cells
have no self demand.
In this same short-width range with both fractions one, the scalar
anchor is \(b\min_j(\ell_j C_j)/2\). Restricting both shifts to the
smaller drift \(\ell_{\min}\) gives the scalar
\(\ell_{\min}^2\min_j C_j\). Hence unequal shifts improve the scalar
by at least the factor \(b/(2\ell_{\min})\) when the smaller
coefficient is positive. The self charges are evaluated at different
scales in the two bounds and must be compared separately.

### A shared assignment bound and an allocation program

The nearly matched reserve (ST11) is available on each label separately.
If \(p_i\le q_i\), write \(d_i=q_i-p_i\) and \(s_i=\min(p_i,1-q_i)\).
The reserve debit obeys
\[
 \frac12\|1_{A_{p_i}}-1_{A_{q_i}}\|_{k_a}^2
 \le \frac{d_i^2}{4}\big(e^a+e^{a\cos(2\pi s_i)}\big).
 \tag{ST25}
\]
The two strips of the centered arc difference each have length \(d_i/2\)
and their cross distance is at least \(s_i\). Indeed the sum of the
unsigned positions in the two opposite strips is in \([p_i,q_i]\)
and circular distance is the minimum of that sum and its complement.
This gives (ST25) also when the larger width exceeds \(1/2\).

Normalize a self row by \(Q_i(v)=G_{F_i}(v)/\min(v,h_i)^2\) as in
(ST13). With the common radial pair weight omitted, (ST24) contributes
to \(D_i\) the signed atom \(\pm\alpha\min(b,h_i)^2/(2b)\) at \(b\),
positive for the shrinking label and negative for each growing label.
For growing label \(j\) it also contributes the density
\(2u_j A_j(\ell_j+v)\min(v,h_j)^2/v^2\) on the transport interval.
A reserved fraction of (ST11) contributes half of each end's
self loss to its respective \(R_i\) and pays its own fraction of
(ST25). Both kinds of measures must use the same underlying
assignment in every row. The prefix comparison (ST13) and its
layer-cake proof apply without symmetry of the label widths.
With the unscaled measures above, a residual prefix price
\(\gamma_i H_i\) costs \(\gamma_i\Delta_1(F_i,F_i)/2\), since
\(\Delta_1(F_i,F_i)=2\int Q_i\,dH_i\).

The head can use the full
[arbitrary-width moment body](THREE_CELL_SIMULTANEOUS_FIRST_MOMENT_ENVELOPE.md#feasible-moments-on-a-single-circle).
Let \(b_i\) be the projection of label coordinate \(i\) in an
orthonormal basis of the centered label plane. Put the angular moments
in the columns of a \(2\times2\) angular-by-label matrix \(U_t\), so
that the three moments are \(U_t b_i\), and write \(G_t=U_t^{\mathsf T}U_t\).
The local Gram domain is exactly
\[
 G_t\succeq0,\qquad
 b_i^{\mathsf T}G_t b_i\le \sin^2(\pi p_i(t))/\pi^2
 \quad(i=1,2,3).
 \tag{ST26}
\]
Necessity follows from the moment caps. Conversely take a square
root of \(G_t\), which gives moments satisfying closure and the caps,
and apply (SM1). For a pair of rows with nonnegative head coefficients
\(W_i\), let \(D=\sum_i W_i b_i b_i^{\mathsf T}\). Any fixed positive
definite \(Z\) gives
\[
 2\operatorname{tr}(U_t D U_s^{\mathsf T})
 \le \operatorname{tr}(G_t D Z^{-1}D)+\operatorname{tr}(G_s Z).
 \tag{ST27}
\]
This is the squared Frobenius norm inequality for
\(U_t D Z^{-1/2}\) and \(U_s Z^{1/2}\). In the equal-pair case
diagonalize in the spectator exchange basis. For each of its eigenvalues
\(D_m\), choose \(Z_m=D_m\sigma_t/\sigma_s\) to recover the
corresponding fixed scalar tangent. A zero eigenvalue can be omitted
in that basis.

For a finite directed discretization, fix these tangents for each
available pair comparison before allocating its weights. One can
also fix a separate tangent for each single-label transport coefficient
and scale the resulting affine estimate. Optimize the fractions,
\(\alpha\), prefix prices \(\gamma_i\), and row support upper bounds
together. The per-label sum of the reserved, transported and other
extracted fractions on a pair is at most one. Signed prefix inequalities
use the linear measures above, taking an upper bound for a positive
demand and a lower bound for each reserve or favorable atom. For each
row's head cost, use a fixed outer polytope of (ST26) and impose that
the support upper bound dominates the affine cost at every vertex.
For example, choose the label-plane vectors
\[
 b_1=(\sqrt{2/3},0),\qquad
 b_2=(-1/\sqrt6,1/\sqrt2),\qquad
 b_3=(-1/\sqrt6,-1/\sqrt2).
\]
Write \(G=\left(\begin{smallmatrix}g&c\\c&h\end{smallmatrix}\right)\), let
\(a_i=\sin(\pi p_i)/\pi\), \(C=a_2^2+a_3^2\), \(D_*=a_3^2-a_2^2\), and
\(H=C-g/3-h\). The three caps and nonnegative diagonals imply
\[
 0\le g\le \min(3a_1^2/2,3C),\quad 0\le H\le C-g/3,\quad
 |2c/\sqrt3-D_*|\le H.
\]
For a signed head matrix \(M\), maximize \(\operatorname{tr}(MG)\)
over this outer polytope. Use the four \((g,H)\) vertices and the
two choices \(2c/\sqrt3=D_*\pm H\) to obtain eight affine
constraints for the support upper bound. When both spectator
widths coincide and \(M\) is diagonal, the construction is exact:
each displayed \((g,H)\) is realized with \(c=0\). One may tighten
it with rational directional PSD tests. For a varying width box,
upper-enclose the caps first and bound the aligned reference terms
in the opposite direction.

With these fixed inputs the objective is linear in all allocation
variables. Applying (ST27) after blending the coefficients, with one
unscaled \(Z\), would introduce quadratic dependence on the allocations.
The strategy-specific tangents avoid it. The resulting program is a
sufficient directed test when its prefix coefficients hold throughout
each continuous source row. It does not by itself establish the sign
of the comparison on any additional range of low-frequency profiles.


### Sampled allocation on asymmetric rows

Take the fixture's zero-based annuli
\(69,72,75,76,77,78,79,80,82,84,86\) and change the two spectator
widths by \(\pm .075(x-1/3)\). Applied to the full fixture this
preserves ordinary balance, since the leading width integrates to
\(1/3\). On the selected rows, use one point per radial panel,
the signed angle prefixes on a grid, and the same Gram and tangent
constraints for all allocation policies. Each pair and label has
one loss budget. The floating-point LP gave the following objectives.

| Allowed allocation | Sampled angular reserve |
| --- | ---: |
| Fixed strict transport threshold | \(-6.5601\cdot10^{-5}\) |
| Fixed inclusive transport threshold | \(-1.1959\cdot10^{-4}\) |
| Optimize near-match and first-mode fractions | \(3.7659\cdot10^{-6}\) |
| Also optimize transport fractions on the inclusive subset | \(1.9575\cdot10^{-5}\) |
| Joint optimization on all available pairs | \(2.0242\cdot10^{-5}\) |

Free allocation makes a substantial difference against the fixed
rules on this sample. Its extra gain beyond the best optimized
restricted bank is about \(6.66\cdot10^{-7}\). These objectives
use sampled radii and prefixes. A directed comparison for
macroscopic asymmetric changes on the active core still requires
bounds throughout every radial and angular panel.
[Reproducible LP experiment](experiment_three_cell_joint_angular_allocations.py).

## Transfer to width profiles with finely averaged balance

The fixed-profile bound (ST15) also compares against width profiles with
arbitrarily large variations inside thin radial panels. The widths must
remain close to the fixture after averaging across those panels.

Let \(r_0=199/200\), \(m_0=483/10^9\), and let \(p^0\) be the law in
(ST15). Use physical radius \(R=|x|\) with probability measure
\(d\omega(R)=R e^{-R^2/2}\,dR\). Subdivide its fixture annuli by any
countable interval partition with lengths at most \(10^{-8}\) in
\(R\). For any balanced width law \(p\), write \(\bar p\) for its
conditional mean on these intervals and define
\[
 e_p=\frac12\int|\bar p-p^0|_1\,d\omega .
\]
Then every ordinary planar partition of widths \(p\) with
\(e_p\le10^{-8}\) satisfies
\[
 S_\rho(T)-S_\rho(A)>82\cdot10^{-9}
 \quad\text{for all }\ |\rho-199/200|\le3\cdot10^{-8}.
 \tag{ST28}
\]

Here is the radius-averaging estimate. Let \(P\) average each label
indicator \(f_i(R,\theta)\) in \(R\) on the radial intervals at fixed
angle, using \(\omega\). Then \(Pf\) is simplex-valued and has width
law \(\bar p\). For any scalar \(0\le a\le1\), in every unit direction
\(v\),
\[
 |\partial_v T_r a(x)|
 =\frac{r}{\sqrt{1-r^2}}\,
     \left|\mathbb E[(v\cdot Z)a(rx+\sqrt{1-r^2}Z)]\right|
 \le L_r=\frac{r}{\sqrt{2\pi(1-r^2)}}.
\]
At \(r_0\), \(L_{r_0}<4\). By self-adjointness,
\(S_{r_0}(f)-S_{r_0}(Pf)=\langle f-Pf,T_{r_0}(f+Pf)\rangle\).
At each angle, subtract the value of each score at the midpoint of
its radial interval. The integral against \(f_i-Pf_i\) is unchanged.
Both summands in each score have Lipschitz constant at most \(L_{r_0}\)
and \(\sum_i|f_i-Pf_i|\le2\). Thus the stability increase is at most
\(2L_{r_0}10^{-8}<8\cdot10^{-8}\). The same proof gives the weighted
bound \(2L_{r_0}\sum_I\omega(I)|I|\) for varying panel lengths. It
also permits leaving \(P\) equal to the identity off the union of
the averaged intervals.

Fractionally recolor \(Pf\) to a simplex-valued function \(g\) with
width law \(p^0\). At each radius, remove the required fraction from
each surplus label and allocate the removed field to the deficient
labels in proportion to their deficits. This changes exactly
\(2e_p\) in summed \(L^1\) norm. If two simplex-valued functions differ
by \(d\), then \(\sum_i d_i=0\). Pairing \(d\) with any simplex-valued
test costs at most \(\sum_i |d_i|/2\) in absolute value pointwise.
Apply this to each of the two score terms in the stability difference.
It follows that \(|S_{r_0}(Pf)-S_{r_0}(g)|\le2e_p\).

The fixed-width certificate applies to \(g\). To see this, on each
circle divide the angular variable into equal intervals shrinking
to points. In each interval assign consecutive arcs with the
integrals of the three components of \(g\) on that interval as their
lengths. All resulting ordinary partitions are measurable and have
exact width law \(p^0\). They converge weakly to \(g\) in Gaussian
\(L^2\), since integrals against functions constant on these angular
intervals agree and such tests approximate every \(L^2\) function.
The OU operator is compact in planar \(L^2\), by its finite-dimensional
Hermite eigenspaces and eigenvalues tending to zero. Stability
therefore converges. This argument uses exact width preservation,
including in the tail.

For rate transport let \(X,Y\) be balanced triples of functions with
unit total squared Gaussian \(L^2\) norm and let \(m>0\) be a lower bound for
\(S_{r_0}(X)-S_{r_0}(Y)\), where \(1-S_{r_0}(X)<1/20\).
Hermite positivity gives monotonicity and convexity for each
stability function and both have value one at rate one.
To the left of \(r_0\), the derivative of \(S_r(X)\) is bounded by
\((1-S_{r_0}(X))/(1-r_0)<10\). To the right, the chord upper
bounds \(S_r(Y)\), while \(S_r(X)\) is nondecreasing. Writing
\(\lambda=(\rho-r_0)/(1-r_0)\) on the right, we get the two lower
bounds
\[
 m-10(r_0-\rho)\quad(\rho\le r_0),\qquad
 (1-\lambda)m-\lambda/20\quad(\rho\ge r_0).
 \tag{ST29}
\]
The three rays of the simplex give
\(1-S_{r_0}(T)\le3\arccos(r_0)/(2\pi)<1/20\).
Indeed the segment between two differently labelled points crosses
one of the rays. The Gaussian normal projections cross its supporting
line with probability \(\arccos(r_0)/\pi\), split equally between the
two rays by central reflection. The last inequality follows from
\(\cos(\pi/30)<199/200\). Use (ST29) with \(X=T\) and \(m=383\cdot10^{-9}\) to prove
(ST28). The loss at the right boundary is at most
\((6\cdot10^{-6})(m+1/20)\), below \(301\cdot10^{-9}\).

### Width variation and the independent-arc obstruction within the family

The comparison permits much larger pointwise width changes than
its panel-mean tolerance. For example, on each panel \(I\) let
\(q_I=(1-10^{-8})p_I^0+10^{-8}(1/3,1/3,1/3)\) and put
\[
 s_I(R)=\frac{2\omega(I\cap(-\infty,R])}{\omega(I)}-1,\qquad
 v_I=(c_I,1/10,-1/10-c_I),\qquad
 c_I=\frac{\min_j q_{I,j}}{100}.
\]
The path \(p_\lambda(R)=q_I+\lambda s_I(R)v_I\), for \(0\le\lambda\le1\),
is continuous in radial \(L^1\). Take \(p=p_{\lambda=1}\). The fixture has \(0\le p_1^0<.36\)
and \(p_2^0=p_3^0>.32\), so these widths lie in the triangle.
Each \(s_I\) is uniform on \([-1,1]\) under the panel probability
measure. The profile is balanced, and \(e_p\le(2/3)10^{-8}\).
All three widths are distinct almost everywhere and each scalar
width law has no atoms. By symmetry of \(s_I\) and convexity of
absolute value,
\[
 \frac12\int|p-p^0|_1\,d\omega\ge\frac1{20}.
\]
Every such width profile is realizable by taking consecutive arcs.
Arbitrary measurable changes with the same panel means are also
covered by (ST28), irrespective of their pointwise size.

There is a smaller subfamily on which the independent aligned-arc
objective still exceeds the simplex stability throughout the rate
band. Keep \(e_p\le10^{-8}\) and require
\(\max_i |p_i-p_i^0|\le3/2000\) almost everywhere. Write \(g^0\) for
the three independent centered arcs at the fixture widths and \(g\)
for those at \(p\). Positive semidefiniteness gives
\[
 S_{r_0}(g)-S_{r_0}(g^0)\ge 2\langle g-g^0,T_{r_0}g^0\rangle .
\]
At radius \(R\), the derivative of the integral of a label's score
over its arc of width \(w\) is the mean of the two endpoint scores
at angles \(\pm\pi w\). This derivative is Lipschitz in \(w\) with
constant \(\pi R L_{r_0}\). With \(\delta_i=p_i-p_i^0\), twice the
linearized integrated score difference thus has an error at most
\(\pi L_{r_0}\int R\sum_i\delta_i^2\,d\omega\).
The zero-sum condition gives \(\sum_i\delta_i^2\le2(3/2000)^2\).
Since \(L_{r_0}<4\) and \(\int R\,d\omega=\sqrt{\pi/2}\), this expense
is less than \(72\cdot10^{-6}\). In the linear term, replace each
endpoint score by its value at the radial midpoint. This costs at
most \(L_{r_0}10^{-8}\int\sum_i|\delta_i|\,d\omega
\le 12\cdot10^{-11}\), using \(\sum_i|\delta_i|\le2(3/2000)\).
The remaining panel-mean linear term costs at most \(2e_p\):
each fixed score is in \([0,1]\), and the three width changes sum
to zero.

The positive polar head of the fixture gives aligned-arc excess
greater than \(75.22\cdot10^{-6}\) at \(r_0\), by the
[directed lower head](check_three_cell_signed_two_mode_no_go_995.py).
The perturbed aligned assignment has unit total squared norm and
its stability at \(r_0\) exceeds that of \(T\). Thus (ST29) applies
with this assignment as \(X\) and with \(Y=T\).
Its aligned excess exceeds \(2.89\cdot10^{-6}\) throughout the
same rate band. One can take a sufficiently small positive
multiple of the \(v_I\) above to realize a law in this subfamily with
atomless widths and unequal labels almost everywhere. Thus there
are entire families for which angular compatibility is needed.
The fine panel-mean hypothesis is essential to this transfer
argument and leaves macroscopic changes to the width law untreated.


### Combining the core and tail perturbations

Take any tail law \(p^h\) as in
[TA9](THREE_CELL_ASYMMETRIC_995_FAMILY.md#asymmetry-on-three-quarters-of-the-radial-mass).
On the core \(t<L_1\) use the panel hypothesis of (ST28), now
with physical radial panel lengths at most \(10^{-9}\) and
integrated mean discrepancy at most \(10^{-9}\). Require \(p=p^h\)
on the tail and retain ordinary balance. Every ordinary realization
of the resulting profile satisfies
\[
 S_\rho(T)-S_\rho(A)>20\cdot10^{-9}
 \quad(\rho\in[.994988,.9950016]).
 \tag{ST30}
\]
To see this take \(P\) to be the identity on the tail, correct
the core widths to the fixture and purify against \(p^h\).
The estimate \(L_\rho<4\) holds throughout the stated band.
At each rate the two core expenses total at most \(10^{-8}\),
subtracted from the uniform reserve of (TA9).
This permits slowly varying asymmetric widths in the tail and
large mean-matched, asymmetric variation inside the same
partition's core.


## Shared first-moment Gram across the allocated pairs

The same loss allocation and prefix constraints also admit a
global head bound that uses all cross-radius Gram blocks at once.
On a finite set of radial samples \(t\), form the vectors \(U_t b_i\)
in one angular frame, as in (ST26). Let \(G\) be the block Gram
with \((t,s)\) block \(U_t^{\mathsf T}U_s\). In particular
\(G\succeq 0\) and \(\operatorname{tr}(B_{ti}G)\le a_i(t)^2\),
where \(B_{ti}\) has just the block \(b_i b_i^{\mathsf T}\) at \((t,t)\).
The off-diagonal objective of the allocated head is \(\operatorname{tr}(KG)\).
The block of \(K\) at \((t,s)\) for \(t\ne s\) is half the allocated
pair matrix \(\sum_i W_i b_i b_i^{\mathsf T}\), and so is its
transpose block. All pair weights are included exactly once.

Take the nonnegative remaining prefix prices \(\gamma_{ti}\)
in the normalization of the allocation script. Their cost is
\(\sum_{ti}\gamma_{ti}(a_i(t)^2-\operatorname{tr}(B_{ti}G))\).
If \(q_{ti}\ge0\) and
\[
 \sum_{ti}(q_{ti}+\gamma_{ti})B_{ti}-K\succeq0,
 \tag{ST31}
\]
the combined head cost is at most
\(\sum_{ti}(q_{ti}+\gamma_{ti})a_i(t)^2\).
This follows by pairing the positive matrix in (ST31) with \(G\)
and then using the caps. It keeps the common three-label
assignment in every harmonic pair and drops only the rank of the
angular Gram. The pair capacity and signed prefix constraints
are unchanged. Fixed vectors testing (ST31) give affine cuts
on the allocation, computed without extra angular quadratures.
A remaining spectral debit \(\varepsilon I\) in (ST31) can
be paid by increasing all \(q_{ti}\) by \(\varepsilon\), since
\(\sum_i b_i b_i^{\mathsf T}=I\). A proof would require a
directed positive matrix check on this corrected dual, as well
as continuous enclosures of the original radial and prefix rows.

The matched eleven-annulus experiment gives a sampled reserve
of approximately \(2.3000\cdot10^{-5}\), versus
\(2.0242\cdot10^{-5}\) with pairwise fixed tangents. The
directional LP proposes the common dual and uses its
smallest eigenvalue for the numerical diagonal correction.
This is a floating-point comparison on sampled rows. The
active-core width comparison still needs continuous radial
enclosures and a full cover of the width parameters.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/experiment_three_cell_joint_angular_allocations.py --shared-head
~~~


## An active-core mean family certified by the shared Gram

Let \(p^0=(x,b,b)\), \(b=(1-x)/2\), be the exact 158-annulus
fixture in (ST15), and let \(h_1,h_2,h_3\) and \(\eta(t)\) be the
leading directions and spectator envelopes of (TA10). Use the
eleven zero-based active-core annuli
\[
  I=\{69,72,75,76,77,78,79,80,82,84,86\}.
\]
On each of these annuli independently choose constant \(H_c,g_c\)
in either row below, and set them zero on the other core annuli.
The last column is a strict lower bound on the simplex deficit
throughout \([.994988,.9950016]\).

| Bound on \(\lvert H_c\rvert\) | Bound on \(\lvert g_c\rvert\) | Interval for every \(\lambda_k\) | Deficit |
| ---: | ---: | ---: | ---: |
| \(.0005\) | \(.004\) | \([158,162]\) | \(3.6\cdot10^{-7}\) |
| \(.001\) | \(.01\) | \([163,165]\) | \(5.1\cdot10^{-7}\) |

Require \(\int H_c\,d\nu=0\) and
\[
  DU_{.995}(p^0)[(H_c,-H_c/2,-H_c/2)]\le0 .                 \tag{ST32}
\]
Here \(U_\rho\) is the aligned stability with all arcs independently
centered. Only the exact linear reference score enters (ST32).
In the tail choose the \(\lambda_k\) independently in the
corresponding row and let \(H_t=-\sum_k\lambda_k h_k\). Choose any \(g_t\) supported on the
tail with \(|g_t|+|H_t|/2\le\eta(t)\) there and
\(\int(g_c+g_t)\,d\nu=0\).
For \(H=H_c+H_t\) and \(g=g_c+g_t\), every planar ordinary
realization of the widths
\[
 (x+H,\ b-H/2+g,\ b-H/2-g)
\]
satisfies the strict comparison in the table for its row. \(\tag{ST33}\)

The two linear equalities for leading balance and zero reference
score leave at least nine independent leading directions on \(I\).
All eleven spectator coordinates have independent signs and
amplitudes, since their mean can be repaired by a constant spectator
shift in the outermost tail. That tail has Gaussian mass above .137,
while \(\int |g_c|\,d\nu<.00056\) even in the larger box. Thus the annular means themselves
can vary, including directions changing the first label, in
addition to the earlier within-annulus fluctuations.
[Leading directions and tail envelope (TA10)–(TA12)](THREE_CELL_ASYMMETRIC_995_FAMILY.md#three-independent-leading-width-directions).

### A uniform directed angular loss on the core box

Write \(d=1-r^2\), \(t=R^2/2\), \(a=2r\sqrt{ts}/d\), where \(r=.995\).
On \(I_i\times I_j\), let \(a_0\ge a\) be the Arb upper endpoint of
the concentration. Relative to the product radial probability \(d\nu(t)d\nu(s)\),
the weight in the angular loss is the Mehler prefactor
\(d^{-1}e^{-r^2(t+s)/d+a}\) times the angular kernel normalized as
\(\exp(a(\cos\theta-1))\).
The cumulative box losses are nonnegative. Their layer weights imply
that this angular loss dominates \(a/a_0\) times the normalized
angular loss at \(a_0\): the ratio of the two derivative weights is
\((a/a_0)\exp((a-a_0)(\cos\theta-1))\ge a/a_0\).
In the Mehler prefactor use the exponent
\[
 \frac r{1+r}(t+s)-\frac r d(\sqrt t-\sqrt s)^2
\]
with a lower sum and an upper absolute difference on the paired
radial rectangle. The exact masses \(\nu(I_i)\nu(I_j)\) then give a
constant positive kernel weight valid over that whole rectangle.

Within each annulus the widths are constant but unknown in the
coordinate boxes of (ST33). Bound the BS3 coefficient using the
lower \(z_b=\cos(\pi(p+q))\) and the upper single-label two-mode
tradeoff \(K\) of GAC29 and GAC20. All these widths are strictly
between zero and one half. For fixed \(z_0=-K/4\) the BS3 coefficient
is nondecreasing in \(z_b\): in its middle regime the secant is the
symmetric exponential average about \(z_0\), increasing with the
half-length. The first and last regimes are constant and increasing,
respectively. For fixed \(z_b\) it is nondecreasing in \(z_0\),
by its lower secant endpoint in the middle regime. This justifies
using the directed endpoints of both width-dependent quantities
simultaneously. The stored rational weights \(w_{ij,k}\) are
verified below the product of these angular and radial lower
coefficients.

Let \(a_{ik}=\sin(\pi p_{ik})/\pi\) be the first moment cap for
annulus \(i\), label \(k\), and let \(u_{ik}\) be the first moment
of that label averaged on \(I_i\) with \(\nu\). These same vectors
occur in every pair. They close across labels and satisfy
\(|u_{ik}|\le a_{ik}\). Averaging the constant allocated kernel
over each paired rectangle therefore yields angular loss at least
\[
 \sum_{i,j,k} w_{ij,k}
           (a_{ik}a_{jk}-u_{ik}\cdot u_{jk}).
\]
Here the sum is ordered, including both orientations of a pair.
Use the equivalent label vectors \((1,0),(0,1),(-1,-1)\)
for ST31, since \(u_{i3}=-u_{i1}-u_{i2}\).
The stored dual prices \(q_{ik}\) are nonnegative. Exact rational
elimination verifies all 22 positive pivots in the joint matrix
with blocks
\(\sum_k(\mathbf1_{\{i=j\}}q_{ik}-w_{ij,k})b_kb_k^{\mathsf T}\).
Thus the required lower bound is
\(\sum_k a_k^{\mathsf T} M_k a_k\) for
\(M_k=(w_{ij,k})_{ij}-\operatorname{diag}(q_{ik})\).
To bound this signed quadratic across the whole width box,
expand it at the reference cap vector. Each cap displacement
has magnitude at most its width displacement. Retaining the
signed linear gradient and bounding the quadratic remainder
entrywise gives lower bounds greater than \(1.31105\cdot10^{-6}\)
and \(8.14697\cdot10^{-7}\), respectively. We use
\(1.3\cdot10^{-6}\) and \(8.1\cdot10^{-7}\) in the rate join. This is a fixed
directed Gram dual over continuous radial pairs and all width
parameters in the box. It allocates only the BS3 first-mode
part of the loss.

### Aligned cost and the rate join

At the reference \(p^0\) the first variation in \(g\) cancels
by spectator symmetry. The three leading directions pay a
credit greater than \(4.7993\cdot10^{-7}\) times the lower
coefficient in the corresponding row, by (TA12). For \(H_c\) use (ST32) at .995 and the
conditional score derivative bound of (TA11). Center each
single-label indicator by \(1/2\) in this derivative, giving
at most \(85\) in absolute value. The directional price
\(2(U_1-(U_2+U_3)/2)\) thus changes by at most
\(340|\rho-.995|\). Multiplying by the radial \(L^1\) mass of
\(H_c\) bounds its entire linear charge.

Use (TA2) for the positive Taylor remainder and omit the
negative term. For spectators, apply the three tier bounds
with \(\eta_0=.00425\) or \(.0105\) on the core and the
original \(\eta_1,\eta_2\) elsewhere. On the core square the cosine of the width sum is
nonpositive. The spectator perturbations on that square vanish
unless at least one endpoint is in \(I\), so use
\(2\eta_0^2 d_l^2 e^{-t_{\min}/d_l}/d_u\). This follows by
bounding the sum of the two spectator costs by the sum of
the squared amplitudes at each endpoint, and integrating the
decoupled exponential. On the other five rectangles use the
same exponential split as in (TA9) with tilts
\(.049,.765,.18,.775,.957\).

For label one the Taylor term is bounded by the ordered integral
of \(H(t)^2\) times the positive Gaussian kernel with the width-sum
cosine coefficient. This uses \((H(t)+H(s))^2\le2H(t)^2+2H(s)^2\)
in (TA2) and symmetry. When \(H_t(t)\ne0\), the perturbed
width sum is at least \(.330-M(.000586)\) and at most one,
where \(M\) is the upper coefficient in the row. The cosine caps
are \(.746,.75\), with respective tilts \(.676,.68\) for the
tail row. On the core row use cosine at most one and
complete the square in \(\sqrt s\). The integrated row is at
most \(e^{-t}(2+2\rho\sqrt{\pi t/(1-\rho^2)})\).
This gives the core debit using \(t\le\sup I\) and its exact
radial mass. Together with the unperturbed upper from (TA9)
and the same simplex curvature bound 500, the aligned excess
throughout the band is below \(9.286\cdot10^{-7}\) and
\(2.842\cdot10^{-7}\), respectively.

For the extracted angular loss apply (TA6)–(TA7) on the core
square, with \(\sup I\) as radial bound and exponent cutoff 16
in (TA7). The loss measure uses the actual profile and assignment
at both rates, and the same radial square. The verified reserve
from ST31 pays the aligned debit and gives (ST33).

Finally, core fine averaging also applies with these variable
mean targets. For a finite-perimeter partition with the stated
tail widths and perimeter at most \(11/5\), average on core
radial panels of physical length at most \(5\cdot10^{-5}\)
inside their fixture annuli. If the resulting means are within
half the summed radial \(L^1\) error \(10^{-8}\) of some (ST33)
target on the core, (FW4) and balanced recoloring as in (TA14)
cost at most \(1.08\cdot10^{-7}\). The deficit is still
greater than \(2.5\cdot10^{-7}\) in the first box and \(4\cdot10^{-7}\)
in the second. The same perimeter ceiling
holds for an actual right contact in the band.
[Core transfer (TA14)](THREE_CELL_ASYMMETRIC_995_FAMILY.md#combine-the-leading-changes-with-arbitrary-core-variation).

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_shared_core_gram_995.py
~~~

[Exact shared-Gram input](three_cell_shared_core_gram_995.json)
· [Directed checker](check_three_cell_shared_core_gram_995.py).


### Independent core mean directions without a sign condition

Drop (ST32) from the two families in (ST33), keeping their full
amplitude boxes, exact balance, tail envelopes and coefficient
intervals. Every ordinary angular realization then has
\(S_\rho(T)-S_\rho(A)>2.1\cdot10^{-7}\) in the first box and
\(>3.4\cdot10^{-7}\) in the second, for every
\(\rho\in[.994988,.9950016]\).                              \(\tag{ST34}\)

Thus all ten independent balanced leading directions are present
in both signs. The eleven spectator means remain independently
selectable, with their common mean repaired in the tail. The
fine-panel transfer described above holds for these unsigned
targets as well. After its \(1.08\cdot10^{-7}\) debit the respective
strict bounds are \(10^{-7}\) and \(2.3\cdot10^{-7}\).

Let \(h_i,g_i\) be the constant perturbations on \(I_i\) and
\(\delta_i=(h_i,-h_i/2+g_i,-h_i/2-g_i)\). At the reference
\(p_{ik}^0\) put \(a^0_{ik}=\sin(\pi p^0_{ik})/\pi\).
Use the same matrices \(M_k\) and constraints (ST31). For
\(v_{ik}=|\delta_{ik}|_{\max}\) and \(G_{ik}=(M_ka_k^0)_i\),
\[
 \left|a_{ik}-a^0_{ik}\right|
       \le v_{ik}\cos(\pi(p_{ik}^0-v_{ik})),\qquad
 \left|a_{ik}-a^0_{ik}-\delta_{ik}\cos(\pi p_{ik}^0)\right|
       \le \frac{\pi v_{ik}^2}{2}\sin(\pi(p_{ik}^0+v_{ik})).
\]
The width box lies in \((0,1/2)\), so the cosine derivative bound
uses its left endpoint and the sine curvature bound its right
endpoint. Expanding \(\sum_k a_k^{\mathsf T}M_ka_k\) and
subtracting the absolute quadratic and sine curvature errors
leaves an affine angular reserve
\[
 J_0+\sum_i \bigl(\omega_i h_i+\chi_i g_i\bigr)
\]
at \(r_0=.995\). The coefficients are those of
\(2\sum_{ik}G_{ik}\cos(\pi p_{ik}^0)\delta_{ik}\).

In (TA6) call the left factor \(\eta_l\). Define
\[
 q=\frac{d_{r_0}}{r_0}
          \left(\frac{u}{d_u}-\frac{r_0}{d_{r_0}}\right),\qquad
 \eta_u=e^{-16q},\qquad
 \varepsilon_u=\eta_u q C e^{-16}.
\]
For \(J>0\), (TA7) at cutoff 16 bounds the right-hand transported
loss below by \(\eta_u J-\varepsilon_u\), using
\(e^{-v}\ge1-v\) with \(v=qCe^{-16}/J\).
Thus the affine reserve applies on both rate slabs, multiplied
by \(\eta_l,\eta_u\) and with the debit \(\varepsilon_u\) on the
right. The same \(h_i,g_i\) are used in the angular and aligned
terms throughout.

For the exact reference charge \(P_i h_i\), differentiate the
polar expansion of the aligned stability (JR8) at \(p^0\).
With \(d=d_{r_0}\), let \(u_{ni}=\mu_n(I_i)\) for
\(\mu_n=\operatorname{Gamma}(1+n/2,d)\), and let
\(b_{nm}=\Gamma(1+n/2)^2/(((n-m)/2)!((n+m)/2)!)\). The summation
uses signed \(m\) with \(|m|\le n\) and \(m\equiv n\bmod 2\).
Put \(c_m(w)=\sin(\pi mw)/(\pi m)\) for \(m\ne0\) and \(c_0(w)=w\).
Writing \(I_j\) here for all fixture annuli, the integrated
price is
\[
 P_i=2d\sum_{n\ge0} r_0^n u_{ni}
       \sum_m b_{nm}\left[
        \cos(\pi m x_i)\sum_j u_{nj}c_m(x_j)
       -\cos(\pi m b_i)\sum_j u_{nj}c_m(b_j)\right].
\]
The spectator difference vanishes at the reference. The
bound \(b_{nm}\le1\), \(|c_m|\le1\) and the \(n+1\) signed
frequencies give absolute uniform convergence of the derivative
series. For the omitted degrees above 100, every active ring
satisfies \(\sup I_i/d<9\) and
\(u_{ni}\le9^{1+n/2}/\Gamma(2+n/2)\). The resulting majorant
\(4d(n+1)r_0^n9^{1+n/2}/\Gamma(2+n/2)\) decreases by a factor
at most \(1/5\) per step of two past 100. Its sum bounds the
absolute tail of each \(P_i\) by \(10^{-14}\). The finite
coefficients are enclosed by incomplete Gamma recurrences.

For either rate factor \(\eta\), joint balance gives
\[
 \sum_i (P_i-\eta\omega_i)h_i
 \le h_{\max}\sum_i
      \left|P_i-\eta\omega_i-\xi\nu(I_i)\right|,
 \qquad \xi=.0038.
\]
Indeed the common price multiplies \(\sum_i\nu(I_i)h_i=0\).
The remaining linear spectator cost is at most
\(\eta g_{\max}\sum_i|\chi_i|\). The old rate-drift and Taylor
remainders hold with either sign of \(h_i\). All previous aligned
costs other than the now retained center price therefore enter
unchanged. The full Arb replay encloses the two unsigned
deficits above \(2.1508\cdot10^{-7}\) and
\(3.4928\cdot10^{-7}\), respectively. This covers the complete
two balanced core boxes over the stated band for their specified
tail family.

[Polar expansion (JR8)](THREE_CELL_JOINT_RADIAL_DUAL.md#exact-finite-joint-feasibility)
· [Directed shared-Gram and core-price replay](check_three_cell_shared_core_gram_995.py).


### Independent means on the entire core

Extend the unsigned family (ST34) to all 105 core annuli, whose
combined radial mass is \(1/4\). Keep the original bounds on
\(H_c\) on the eleven distinguished annuli \(I\). On the
remaining 94 core annuli choose leading means independently with
absolute bound \(.00002\) in the first box and \(.00006\) in
the second. The only restrictions on these means are ordinary
balance \(\int H_c\,d\nu=0\) and nonnegativity of the widths.
In particular, the first width can increase from zero wherever
the reference first width vanishes. There are 104 independent
balanced mean parameters in the feasible family.

The spectator perturbation \(g_c\) can be arbitrary measurable
throughout the core, with the original absolute bounds \(.004\)
and \(.01\), respectively. Retain the same tail laws and rate
band as in (ST34). One may take \(H_c\) constant on each annulus,
or split every annulus into panels of physical radial length at
most \(10^{-5}\) and take any measurable \(H_c\) with the same
bound and the chosen annular mean on each of its panels.
For every ordinary angular realization the simplex deficit
exceeds \(1.5\cdot10^{-7}\) in the first box and
\(1.9\cdot10^{-7}\) in the second throughout
\([.994988,.9950016]\).                                   \(\tag{ST35}\)

The angular certificate needs no new kernel or dual directions.
On a paired active rectangle (ST31) applies to the radial
average of each cap and the same radial average of each true
angular first moment. In detail the lower kernel weight from
(ST33) holds for every pair of widths in the box. Its contribution
to the lower bound is the weight times the product of the
average caps minus the dot product of the average true moments.
The average moments still close across labels, with their norms
bounded by the average caps. The Taylor bound on these caps
from (ST34) uses the linear perturbation at the average
width and the same pointwise quadratic errors. This gives
the unchanged affine lower bound using the means on \(I\).

To pay for arbitrary spectator changes on the full core square,
retain the negative cosine in the kernel of (TA2).
Set \(a=.00425\) or \(.0105\) as in (ST33), and
\(\lambda=-l\cos(\pi(2\cdot .335-2a))>0\). Throughout the
width perturbation each spectator width is between
\(.335-a\) and \(1/2+a\). The left endpoint of the width-sum
interval therefore supplies an upper bound on its cosine.
After multiplying by the ordinary radial densities, the
positive core-core Taylor term is bounded by
\[
  \frac{2a^2d_l^2}{d_u}\int_0^\infty\!\int_0^\infty
      e^{-x-y-2\lambda\sqrt{xy}}\,dx\,dy
  =\frac{2a^2d_l^2}{d_u}\int_0^1
         \frac{dz}{(1+2\lambda\sqrt{z(1-z)})^2}.
\]
This substitutes \(t=d_l x,s=d_l y\), then
\(z=x/(x+y)\), and integrates \(x+y\). Symmetry and monotonic
decrease on \([0,1/2]\) give the 512-panel upper Riemann sum
used in the checker. The other five spectator rectangles retain
their old width bounds and charges.

The extra leading means pay the same reference price as (ST34).
Compute its integrated value \(P_i\) for every core annulus,
and subtract \(\xi\nu(I_i)\) with the *same* ordinary balance
price \(\xi=.0038\) on both the angular active and added annuli.
The added annulus \(i\) contributes at most its amplitude times
\(|P_i-\xi\nu(I_i)|\) to the debit. At \(x_i=0\) use the positive
part because the mean perturbation is nonnegative. For this
larger radial support \(\sup I_i/d<29\). The 230-degree polar
head uses the same derivative formula as (ST34). Its omitted
degree majorant with \(29\) in place of \(9\) decreases by a
factor at most \(1/4\) per step of two past 230. The replay
again certifies an absolute tail below \(10^{-14}\) per price.
The added rate drift is bounded by 340 times the rate
displacement times the added radial \(L^1\) mass. The Taylor
debit of the extra leading perturbations uses the same integrated
row as (ST33) with \(t\le\log(4/3)\).

For measurable variation within a radial panel, its difference
from the chosen annular mean has zero panel average. The
physical radial Lipschitz bound of the reference leading price
is \(4u/\sqrt{2\pi d_u}<16\), since the width angle is fixed
within each fixture annulus and each conditional score has that
bound without the factor four. Subtract the price at the
physical midpoint of each panel. If the bound on \(H_c\) there
is \(a_i\), the mean absolute deviation of \(H_c\) from its
panel average is at most \(a_i\), by the variance bound for a
variable in \([-a_i,a_i]\). Thus the extra price debit is at
most \(8\cdot10^{-5}\sum_i a_i\nu(I_i)\). The quadratic and
rate-drift costs already use the full pointwise width bounds.
The two directed deficit lower enclosures for this full family
exceed \(1.5649\cdot10^{-7}\) and \(1.9797\cdot10^{-7}\).
For targets constant on the transfer panels, the inherited
finite-perimeter fine-panel transfer of (ST33) can also be
applied. Its deficit bounds exceed \(4.2\cdot10^{-8}\) and
\(8.2\cdot10^{-8}\).

[Directed full-core replay](check_three_cell_shared_core_gram_995.py).
