# Fragmented circular slices can beat every consecutive realization

There is a balanced circular width profile with every width
strictly positive for which a partition with fragmented circular
slices beats every consecutive-arc realization by more than
\(1/2500\) throughout \([.40,.995]\). The same comparison holds
for arbitrary balanced width profiles within radial \(L^1\)
distance \(1/10000\) of this profile. In particular the
neighborhood includes asymmetric widths. There is also a
strict comparison for the center of the neighborhood for
all sufficiently high correlations by Gaussian perimeter.

This is a fixed-width comparison between ordinary planar
partitions. It does not assert a violation of the unrestricted
simplex inequality.

## The balanced profile and its two realizations

Use \(t=|x|^2/2\) and \(d\nu(t)=e^{-t}dt\). Put \(c=2\pi/5\)
and choose \(t_0>0\) so the function
\[
 x(t)=\min\{1,\max\{0,c^{-1}\log(t/t_0)\}\}
\]
has \(\nu\)-mean \(1/3\). Layer cake writes its mean as
\[
       \int_0^1 e^{-t_0 e^{cu}}\,du
       =\frac{\Gamma(0,t_0)-\Gamma(0,e^c t_0)}{c},
                                                               \tag{FP1}
\]
with \(\Gamma\) the upper incomplete gamma function. This is
continuous strictly decreasing from one to zero, so the scale
is unique. Put \(t_1=e^ct_0\) and
\(p=(x,(1-x)/2,(1-x)/2)\). The comparison of angular layouts
below uses exactly these balanced widths.

Write angles in radians. The consecutive realization \(A\)
uses label 2 on \([\pi x,\pi]\) and its reflection for label 3,
with label 1 the complement. This realizes the best
consecutive-arc value, even allowing arbitrary rotations
or cyclic orders at different radii. Indeed the equal-pair
untwisting theorem gives this upper bound separately on
each radius pair, with a single common pose attaining it.
Its pair comparison includes opposite cyclic orders and
widths zero or one by continuity.
[Exact equal-pair untwisting](THREE_CELL_EQUAL_PAIR_UNTWISTING.md#untwisting-consecutive-arcs)

The fragmented realization \(B\) retains \(A\) outside
\([t_0,t_1]\). Inside, put label 2 on
\([\pi x/2,\pi-\pi x/2]\) and its reflection for label 3.
Label 1 consists there of two opposite arcs centered at
zero and \(\pi\). This changes the layout while preserving
every width and all three ordinary Gaussian masses.

## Directed comparison on the full finite band

In angular modes \(m\ge1\), an orthonormal complex planar
Gaussian chaos basis uses
\[
 \sqrt{\frac{j!}{(j+m)!}}\,
         e^{im\theta} t^{m/2}L_j^{(m)}(t),\qquad j\ge0,
\]
and its conjugate, in degree \(m+2j\).
Indeed Laguerre orthogonality has weight \(t^me^{-t}dt\).
The factors \(e^{im\theta}t^{m/2}\) are homogeneous
polynomials, and the functions are orthogonal to lower
total degrees by angular and radial orthogonality.
The radial \(m=0\) terms agree for both layouts. The
positive modes of labels 2 and 3 are conjugate.
If the normalized coefficient of label 2 for one such
basis element is \(z\), the nonnegative contribution
summed over the three labels in that element is
\(6(\operatorname{Re}z)^2+2(\operatorname{Im}z)^2\),
since the nonconstant coefficient of label 1 is
\(-z-\bar z\).

The arc integrals for label 2 have denominator \(2\pi i m\).
Their numerators on \([t_0,t_1]\) are
\[
 e^{-im\pi x}-(-1)^m
       \qquad\text{and}\qquad
 e^{-im\pi x/2}-(-1)^me^{im\pi x/2},
\]
respectively. Below \(t_0\) both numerators are \(1-(-1)^m\);
above \(t_1\) they vanish. On the transition interval the
complex exponentials are powers
\((t/t_0)^{-im\pi/c}\) and
\((t/t_0)^{\mp im\pi/(2c)}\).
Thus the required moments against \(t^{j+m/2}e^{-t}dt\)
are lower incomplete gamma differences of complex order.
For example
\[
 \int_{t_0}^{t_1}(t/t_0)^{i\eta} t^{v-1}e^{-t}dt
   =t_0^{-i\eta}\big[\gamma(v+i\eta,t_1)-\gamma(v+i\eta,t_0)\big].
\]
The replay increases the order by its exact integration-by-parts
recurrence. It applies the Laguerre coefficients by convolution,
using
\(\binom{j+m}{j-k}/k!=(j+m)!/[(j-k)!(m+k)!k!]\).
Taking both angular signs gives all nonradial Hermite energies
through degree \(700\) for each layout.

Put \(W_n^A,W_n^B\) for those retained nonradial weights.
The two full nonradial masses are the same, namely
\(5/6-(3/2)\int x^2\,d\nu\) by angular Parseval and balance.
For its upper bound use a lower sum for
\[
                  \int x^2\,d\nu=\int_0^1 2u e^{-t_0e^{cu}}\,du
\]
with \(1024\) panels and exact weights in \(2u\,du\).
Subtract the smaller retained mass to upper bound each remaining
mass by a common \(M_{\rm tail}\). By positivity, the absolute
difference of the two tail stabilities is at most
\(M_{\rm tail}\rho^{701}\). The checker gives
\(M_{\rm tail}<.019912\). It encloses the signed lower bound
\[
        S_\rho(B)-S_\rho(A)\ \ge\
          \sum_{n\le700}\rho^n(W_n^B-W_n^A)
                          -M_{\rm tail}\rho^{701}                \tag{FP2}
\]
on \(5950\) closed correlation intervals of length \(10^{-4}\)
covering \([.40,.995]\). All coefficients and the balance scale
are computed with directed arithmetic. The smallest certified
lower bound exceeds \(.0010753\).

## A positive, asymmetric width neighborhood

Set \(\varepsilon=10^{-5}\) and replace \(x\) by
\(x_\varepsilon=2\varepsilon/3+(1-2\varepsilon)x\).
The result \(p_\varepsilon\) is balanced with strictly positive
widths. Use the same radial bands and the corresponding arc
widths in each realization. The assignment changes on circular
mass exactly \(|x_\varepsilon-x|\) for both layouts, since each
layout's label-1 regions increase by adding from labels 2 and 3
as the width increases. Thus the loss in their relative
stability comparison is at most \(16\varepsilon/3\), from
\(|S_\rho(A)-S_\rho(B)|\le 2\gamma(A\ne B)\).

Given any ordinary consecutive realization of a balanced
profile \(q\), keep its starting angle and cyclic order and
insert the widths \(p_\varepsilon\). The sum of the two
endpoint movements in turns is at most
\(\sum_i|q_i-p_{\varepsilon,i}|\), so its stability is at most
the consecutive optimum for \(p_\varepsilon\) plus twice the
radial \(L^1\) distance. Endpoints of empty arcs may be
specified in the same order with repeated endpoint values.

For the fragmented competitor of \(q\), use the same radial
bands with the label-1 splits in equal parts. Inside the
transition the four endpoints in turns are
\[
 -q_1/4,\qquad q_1/4,\qquad q_1/4+q_2,\qquad 3q_1/4+q_2 .
\]
They move in total by at most twice the vector width change.
The same upper bound holds at the three consecutive endpoints
outside the transition, where the label-1 arc is centered.
The stability lost from this transfer is at most four times
the radial \(L^1\) distance. Applying both constructions
with \(\|q-p_\varepsilon\|_{L^1(\nu;\ell^1)}\le10^{-4}\)
to (FP2) proves the stated gap \(>1/2500\). The balance is
exact in both constructions because they have the stated
circular widths. Thus the width neighborhood is not restricted
to equal secondary widths.

## The leading near-one obstruction

The same center profile \(p_\varepsilon\) has all three
widths positive. In physical radius \(R=\sqrt{2t}\), write
\(u=\pi R x_\varepsilon'(R)\). On the transition annulus
\(u=5(1-2\varepsilon)\), and elsewhere \(u=0\).
The polar perimeter bound for a consecutive arrangement has
density \(1+2\sqrt{1+u^2}\) before the radial Gaussian factor.
The centered consecutive arrangement attains this bound.
On the transition the fragmented arrangement has four cuts
with opposite velocities of magnitude \(|u|/2\), giving
density \(2\sqrt{4+u^2}\). These are the triangle and path
costs in (PF1)–(PF2).
[Spherical perimeter slicing](https://link.springer.com/article/10.1007/s00526-020-01786-6)
· [Polar cluster perimeter (PF1–PF2)](THREE_CELL_POLAR_PERIMETER_FLOW.md)

The switching circles cost perimeter only at angles on which
the two traces disagree. At the inner transition radius this
fraction is \(x_\varepsilon=2\varepsilon/3\), because the
two layouts have the same colors outside the differing
label-1 intervals. At the outer transition radius it is at
most \(2(1-x_\varepsilon)=8\varepsilon/3\), by the mass of
the union of the two layouts' non-label-1 arcs. Multiply each
fraction by \(Re^{-R^2/2}\le e^{-1/2}\). The combined
additional perimeter is \(<3\varepsilon\).

The balance enclosure gives
\([11/10,2]\subset[\sqrt{2t_0},\sqrt{2t_1}]\).
Throughout this interval the density gain
\(1+2\sqrt{1+u^2}-2\sqrt{4+u^2}\) exceeds \(.42\).
The total perimeter gap in favor of fragmentation is
therefore at least
\[
                    \frac{.9\cdot .42\,e^{-2}}{2\pi}
                                         -3\varepsilon>.008 .
\]
For these two fixed layouts the Gaussian noise-to-perimeter
limit converts this to a strict stability advantage for all
sufficiently high correlations. The consecutive value used
here is the exact untwisted optimum at every rate, so there
is no moving-competitor regularity assumption. This qualitative
endpoint does not assert overlap with the finite band.
[Fixed-shape Gaussian perimeter limit](GAUSSIAN_FIXED_PARTITION_CONTACT_BOUNDS.md#each-fixed-shape-has-finitely-many-positive-contacts)

## Replay

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_fragmented_width_obstruction.py
~~~

[Directed balance, Hermite cover, and perimeter margins](check_three_cell_fragmented_width_obstruction.py)
