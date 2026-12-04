# Positive cost on every slice of a common angular moment

For \(J=14,\ N=12\) in (DV6), write \(m=\int F_r(t,p(t))\,d\nu(t)\)
and \(C=-H_r\), where \(d\nu=e^{-t}dt\). A fixed unit direction \(e\)
supported on the label-common positive angular coordinates satisfies
\[
  \int\sup_{p\in\Delta_3,\ p\ne b}
      \frac{|e\cdot F_r(t,p)|^2}{C(t,p)}\,d\nu(t)
       <\begin{cases}
           0.514,& 197/250\le r\le4/5,\\
           0.542,& 197/250\le r\le17/20.
         \end{cases}                                             \tag{CM1}
\]
The bound holds for every width at each radius. The axis is the
integer list AXIS_WEIGHTS in the checker, divided by its Euclidean
norm and tensored with \((1,1,1)/\sqrt3\). Coordinates use increasing
polar degree \(n\), then increasing positive harmonic \(m\) of the
same parity. Each positive harmonic combines the identical \(m\) and
\(-m\) real coefficients with the factor \(\sqrt2\).
[Exact polar comparison](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [Scalar slice reduction](THREE_CELL_HOMOGENEOUS_DILATION.md#bounds-that-retain-the-amplitude)

Set \(f=e\cdot F_r\), \(s=e\cdot m\), and let \(\sigma_r(t)\) be the
pointwise ratio upper bound furnished by the proof of (CM1).
Choose \(\gamma=0.514\) on the first band and \(\gamma=0.542\) on
the wider band. There is a nonnegative integrable function \(k_s\)
of integral \(s^2\) with
\[
 C-2sf+k_s\ \ge\ (1-\gamma)C\quad\text{pointwise}.                 \tag{CM2}
\]
Indeed \(2sf\le\gamma C+s^2\sigma_r/\gamma\) since
\(f^2\le C\sigma_r\). Set \(k_s=s^2\sigma_r/\gamma\) and add a
nonnegative constant to bring the integral to \(s^2\).
Consequently the perpendicular-moment test can use a strictly
positive cost on every scalar slice away from the zero width
deviation. For any balanced profile with nonnegative DV6 upper
bound, Cauchy–Schwarz also implies
\[
                 |s|^2\le\gamma\int C\,d\nu\le \gamma\|m\|^2.
                                                                    \tag{CM3}
\]
The same axis has a positive response for \(t>0,\ p\ne b\), and
\[
  0\le s <\begin{cases}
           0.590,& 197/250\le r\le4/5,\\
           0.613,& 197/250\le r\le17/20.
          \end{cases}                                             \tag{CM4}
\]
The case \(s=0\) forces the constant widths. The signed range and the
positive cost apply on every scalar slice. All directions perpendicular
to \(e\) still enter the comparison.

## Directed bound for the common response

Put \(u=\sqrt t\), \(\kappa=r^2/(1-r^2)\),
\(z=p-b\), and \(a_m(p_i)=\sin(m\pi p_i)/(m\pi)\).
The common response has the form
\(f(t,p)=\sum_{m=1}^{12} d_m(t)\sum_i(a_m(p_i)-a_m(1/3))\).
Writing \(q'_{n,m}=2^{1-n}\binom{n}{(n-m)/2}\) for the combined
positive harmonic weight, the contribution of the \((n,m)\) axis entry
to \(d_m\) is
\[
  \frac{e_{nm}}{\sqrt3}
     \sqrt{\frac{q'_{n,m}(2r)^n}{(1-r^2)^{n+1}n!}}\ u^n e^{-\kappa u^2}.
                                                                    \tag{CM5}
\]
Here \(e_{nm}\) is the corresponding normalized scalar axis coordinate.
The coefficient of \(z_i\) cancels when summed over labels. With
\(W=\tfrac{\pi}{2}\sum_m m|d_m|\), the sine Taylor formula yields
\(|f(t,p)|\le W(t)|z|^2\). The checker uses the termwise maximum before
summing the contributions in (CM5) for a majorant of \(W\).

The global cost inequality \(C\ge0.15\min(u,1)|z|^2\) follows from
the odd degrees \(1,3,5,7\) in (LB2) and the tail bound (HD3).
The checker recalculates the minima on \(x=\kappa u^2\) intervals
\([1,3]\) and \([3,6]\) with the larger rate endpoint \(17/20\).
For \(x\le1\), \(a_1\ge\sqrt{\pi x}e^{-1}\) and
\(\sqrt{x}\ge\min(u,1)\). For \(x\ge6\), (HD3) gives
\(C\ge0.6|z|^2\) after subtraction of the radial remainder.
[Odd degree lower bounds, LB2](THREE_CELL_WEIGHTED_DV6_LOCAL_BASIN.md#pointwise-cost)
· [Far radial cost, HD3](THREE_CELL_HOMOGENEOUS_DILATION.md#explicit-radial-endpoint-bounds-for-amplitude-sensitive-tests)

### Positivity of the common response

For any positive integer \(m\), set \(S_m=\sum_i\sin(m\pi p_i)\).
The bound \(|S_m|\le3\sqrt3/2\) follows by factoring the sine sum.
For odd \(m\) its absolute value is \(4|\prod_i\cos(m\pi p_i/2)|\).
For even \(m\) it is \(4|\prod_i\sin(m\pi p_i/2)|\).
In the even case shift the three angles by \(-\pi/2\) to write the
product with cosines. In both cases reduce each angle modulo \(\pi\)
to \([-\pi/2,\pi/2]\). Their sum remains an odd multiple of \(\pi/2\),
so log-concavity of cosine bounds the absolute product by
\(\cos^3(\pi/6)\). Boundary angles with a zero cosine already have
zero product. In particular every retained harmonic has nonnegative
combined angular diagonal loss and variance diagonal, since
\(\sin(m\pi/3)[3\sin(m\pi/3)-S_m]\ge0\).

For the first harmonic the sharp summed sine loss gives
\[
 \sum_i (a_1(1/3)-a_1(p_i))\ \ge\
                 \frac{9\sqrt3-12}{\pi}|z|^2.
\]
For \(m=2\), use \(S_2=4\prod_i\sin(\pi p_i)\) and
\((\log\sin(\pi y))''\le-\pi^2\) on \(0<y<1\). This gives
\(S_2\le(3\sqrt3/2)e^{-\pi^2|z|^2/2}\).
Taking the chord of \(1-e^{-\pi^2 v/2}\) on \(0\le v\le2/3\) yields
\[
 \sum_i(a_2(1/3)-a_2(p_i))\ \ge\
      \frac{9\sqrt3}{8\pi}(1-e^{-\pi^2/3})\,|z|^2 .
\]
For \(m=4\), the general sine bound gives
\(\sum_i(a_4(p_i)-a_4(1/3))\ge0\). Its axis coefficients are
nonnegative. On each odd or even degree the checker factors out
the common positive radial term in (CM5). The signed first
harmonic term for odd degrees, or the signed second harmonic
term for even degrees, pays for every remaining term using
\(\big|\sum_i(a_m(p_i)-a_m(1/3))\big|\le(m\pi/2)|z|^2\)
and the favorable sign of the fourth harmonic.
This certifies a positive response at every nonconstant width.
[Sharp summed sine loss](THREE_CELL_EARLY_DIRECTIONAL_788.md#sharp-summed-sine-loss-for-every-number-of-labels)

### Radial panels and width interpolation

For each closed rate slab of width \(1/500\), split
\(u\in[1/16,3]\) into 188 panels of width \(1/64\).
On one panel the coefficient ranges in (CM5) use the extrema
of \(u^n e^{-k u^2}\) at both endpoints and, for the maximum,
the critical point if it lies on the panel. The endpoint bounds
for \(k=\kappa\) use monotonicity in \(\kappa\).

Write the exact cost as \(\sum_n a_n(x)B_n(p)-\epsilon_J w|z|^2\)
with \(a_n(x)=e^{-x}(2\sqrt{x})^n\Gamma(1+n/2)/n!\).
For \(n\le12\), \(B_n\) combines the diagonal loss and the squared
angular increment. This equals \(2\sum_m q'_{n,m}a_m(b)
\sum_i(a_m(b)-a_m(p_i))\). For \(n>12\), \(B_n\) is the diagonal
loss alone. In both cases \(B_n\ge0\) by (DV7).
Discard \(n>44\), replace \(a_n(x)\) by its panel minimum at the
endpoints of the \(x\) range, and replace \(\epsilon_J w\)
by a panel upper bound. This gives a separable minorant of \(C\).
Each one-width second derivative of \(B_n\) is at most \(2\).

If \(|z|\le3/40\), use \(f^2/C\le
(3/40)^2 W^2/(0.15\min(u,1))\).
Otherwise round each width to a neighbor on the grid of denominator 72
with the sum constraint and with mean \(p\). This is possible by randomly
rounding one width up when the sum of the fractional parts is one,
or rounding one down when it is two. Each mean squared error is at
most \(1/(4\cdot72^2)\), and a vertex has distance from \(p\) at most
\(\sqrt2/72\). A separable function with each scalar second
derivative bounded above by \(L\) is bounded below by the interpolation
of its vertex values minus \(3L/(8\cdot72^2)\). The upper interpolation
uses a lower second-derivative bound in the same way.

Thus on a radial panel there are nodal upper bounds \(U_j\) on
the absolute response, including the interpolation error, and
positive nodal bounds \(L_j\) on the cost after the error subtraction.
It follows for the same rounding weights \(\lambda_j\) that
\[
  \frac{f^2}{C}\le
    \frac{(\sum_j\lambda_j U_j)^2}{\sum_j\lambda_j L_j}
    \le\max_j \frac{U_j^2}{L_j}.
\]
Only grid triples with \(|p_j-b|\ge3/40-\sqrt2/72\) are required.
Both functions are label-symmetric, so the checker uses their
sorted triples. Multiply each panel bound by its exact radial
mass and sum using directed Arb arithmetic.

### Origin and tail

Below \(u=1/16\) the first-degree argument in (HD4) with the extended
rate endpoint gives \(C\ge u|z|^2\). If \(W(t)\le g_0 u\) there,
the origin integral is at most \(4g_0^2(1/16)^3/9\).
Above \(u=3\) one has \(x\ge6\), so use \(f^2/C\le(10/9)W^2\).
Use the positive polynomial majorant of \(e^{\kappa_{\min}t}W(t)\)
in \(u\) and integrate its square times \(e^{-(1+2\kappa_{\min})t}\)
by incomplete gamma integrals. These two explicit majorants
and the constant panel bounds define \(\sigma_r\) in (CM2).
The same nodal estimates give a direct upper bound on the integral
of the pointwise absolute response. At the two radial ends integrate
the first power of the polynomial upper bound on \(W\) times
\(2/3\), instead of the squared ratio majorant. The largest enclosed
moments are below \(0.589471\) through \(4/5\) and \(0.612073\)
through \(17/20\), giving (CM4).
The largest enclosed ratio integrals are below \(0.513030\) through
\(4/5\) and \(0.541270\) through \(17/20\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_common_moment_axis.py

[Directed checker](check_three_cell_common_moment_axis.py)

## A directed cone of perpendicular directions

For the order \(J=14,\ N=12\) model (DV6), write \(m=\int F_r(t,p(t))d\nu\).
Use the same unit label-common axis \(e\) as in (CM1)
and the exact unit perpendicular vector \(u\). On the complete
rectangle
\[
  197/250\le r\le4/5,\qquad
  l=39/100\le s=e\cdot m\le h=41/100,
\]
an adverse profile must satisfy
\[
  (u\cdot(m-se))_+^2\le
                   \tfrac{37}{40}\|m-se\|^2.                 \tag{CM6}
\]
The same result holds for the simultaneous label permutations of
\(u\), since \(e\) is label-common. This eliminates explicit ray
cones on the scalar slice band. The inequality for all perpendicular
directions remains open.

Put \(f=e\cdot F_r\), and use nonnegative radial step functions
\(B,a\) of ordinary integral one. Their step values and radial
integration weights are specified by the checker. Set
\[
 D=C-(l+h)f+lh B,\qquad
 Y=u\cdot F_r-\xi\cdot(p-b)-q(f-sa).
\]
The balance and scalar prices both integrate to zero on the
target slice. In particular \(\int Y=u\cdot(m-se)\).
Since \((l+h)s-lh\ge s^2\),
\[
 X_r(p)\le\|m\|^2-\int C
            \le\|m-se\|^2-\int D.
\]
The checker bounds \(D(t,p)>0\) for \(p\ne b\), and obtains
\(\int\sup_p Y_+^2/D\,d\nu<37/40\). A zero-width-departure
point with \(D=0\) occurs only in the tail where \(Y=0\), and
uses the value zero for this ratio. Cauchy and the preceding
inequalities yield (CM6).

In the core set \(0\le y=\sqrt t\le5/2\), retain the diagonal
through angular polar degree 50 in \(C\). The omitted diagonal
charges are nonnegative by (DV7). Both \(B,a\) are constant on
each of 960 panels of length \(1/384\) in \(y\). Their exact
masses are computed with the Gaussian radial panel weights
\(e^{-y_{\rm left}^2}-e^{-y_{\rm right}^2}\).
For pricing \(q s a(t)\) the checker takes the greater endpoint
over \(s\in[l,h]\). All remaining coefficients are enclosed
over each directed rate slab. In particular the associated
Laguerre polynomials here are evaluated in fixed radial
polynomial form before multiplying by interval rate powers.

The function \((Y,D)\mapsto Y_+^2/D\) is convex for positive
\(D\), by the perspective of the convex squared positive part.
On a radial panel, interpolate the numerator and denominator
linearly between its endpoints. Any twice differentiable component
has an interpolation error at most the squared panel length times
the supremum of its absolute second derivative divided by eight.
This bounds the signed interpolation errors by enlarging \(Y\)
and decreasing \(D\) at both endpoints. In \(p\) use the
triangulation of the mass simplex on the denominator-200 grid.
Each coefficient contribution is a sum of scalar width functions.
For each width, its values at the triangle vertices lie in an
interval of length \(1/200\). The barycentric variance is
at most \(1/(4\cdot 200^2)\), so Taylor expansion about the
barycenter gives error at most the matching second-derivative
bound divided by \(8\cdot 200^2\). The two interpolations
now bound the ratio by the largest corrected positive quotient
at the panel endpoints and width vertices.

The checker evaluates the finite quotients on the grid with
signed dyadic roundings at scale \(2^{24}\). It checks an
integer magnitude bound on each feature product, and checks
strict positivity before forming the quotient. The final quotient
is rounded upward using integer division, after rounding its
nonnegative numerator up and its positive denominator down.
The integrated bound is rounded with Arb.

For the tail \(t>(5/2)^2\) both step functions vanish and
(HD3) bounds \(C\) below by \( (641/1000-\epsilon_{14})|p-b|^2\).
The common response uses
\(\left|\sum_i\Delta_{i,m}\right|\le (m\pi/2)|p-b|^2\)
by Taylor expansion and cancellation of the linear term.
Its tail coefficient is bounded above at the first tail radius.
This uses monotonicity of the absolute monomial envelopes
\(y^n e^{-r^2y^2/(1-r^2)}\) there for all retained \(n\le12\).
Hence \(D\ge c|p-b|^2\) with an explicit positive \(c\).
The numerator, divided by \(|p-b|\), is bounded by the norm
of the radial Laguerre part plus a constant upper bound on the
finite angular part of the tail. For the latter use
\(|\Delta_{i,m}|\le |p_i-b_i|\) and the same monotone envelopes.
The exact tail quadratic form of the radial polynomials is
evaluated by incomplete gamma integrals of their products.
Minkowski in the radial tail bounds the squared total numerator.

The six checked quotient upper bounds, in order from \(r=.788\)
to \(r=.80\) on slabs of length \(1/500\), are \(0.922839\),
\(0.901768\), \(0.891839\), \(0.887250\), \(0.885663\) and
\(0.885956\), all below \(37/40\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_scalar_slice_ray.py

[Directed checker for the perpendicular direction](check_three_cell_scalar_slice_ray.py)
· [Exact input](three_cell_scalar_slice_ray_input.json)

## Constraints on the separate common coordinates

For a retained positive harmonic let \(w_{n,m}\) denote the
label-common moment coordinate and set
\(a^b_m=a_m(1/3)\), \(\lambda_{n,m}=\sqrt{3b_n q'_{n,m}}|a^b_m|\).
The sign of \(w_{n,m}\) is opposite to \(a^b_m\) when the latter
is nonzero, by the sine bound above. For an adverse balanced
profile, the nonnegative harmonic losses give
\[
  \sum_{n\le N,\,m>0}2\lambda_{n,m}|w_{n,m}|
     \ \le\ \int C\,d\nu+\epsilon_J\int w|p-b|^2\,d\nu
     \ \le\ (1+\tfrac{20}{3}\epsilon_J)\|m\|^2 .                   \tag{CM7}
\]
Indeed the integrated loss in the combined diagonal cost of
a retained harmonic is
\(-2\sqrt{3b_nq'_{n,m}}a^b_m w_{n,m}\). The remaining diagonal
degrees have nonnegative loss. For the last bound use the lower
cost \(0.15w|z|^2\) and \(\int C\le\|m\|^2\).
Every radial common coordinate is zero by \(\sum_i z_i=0\).

For harmonics \(m=1,2\), the sine sum \(S_m\) is nonnegative.
It follows that \(|w_{n,m}|\le\lambda_{n,m}\), so
\(w_{n,m}^2\le\lambda_{n,m}|w_{n,m}|\). In (DV6) these positive
common squares can therefore be omitted at a cost of at most
half the combined pointwise loss of their harmonics.

For a harmonic index \(j=3k>0\), the common response is cubic
at the equal widths. In fact
\[
   \sum_i(a_j(p_i)-a_j(b_i))
      =\frac{4(-1)^{k+1}}{j\pi}\prod_i\sin(j\pi z_i/2),\qquad
   \left|\sum_i(a_j(p_i)-a_j(b_i))\right|
      \le \frac{(j\pi)^2}{6\sqrt6}|z|^3 .                         \tag{CM8}
\]
Use the sine sum identity with \(\sum_i z_i=0\) for the equality.
The absolute product of three zero-sum components of norm one
is at most \(1/(3\sqrt6)\), as follows by parametrizing their
circle by \(\sqrt{2/3}\cos(\theta+2j\pi/3)\) for \(j=0,1,2\)
and multiplying. Apply \(|\sin u|\le |u|\) for the bound.
Equations (CM7)–(CM8) constrain the actual common coordinates
even when the local widths are allowed to vary independently
at each radius.
