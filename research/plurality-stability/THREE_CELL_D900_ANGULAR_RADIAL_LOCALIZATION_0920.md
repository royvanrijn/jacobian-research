# Radial localization of angular modes on the .920 low ray

A formal spectrum in the low positive D900 ray can satisfy
the exact contact value and slope, every conditional upper
anchor, the full labelled angular Gram matrices and the
conditional covariance (CF1). A universal constraint on the
radial localization of angular modes excludes that spectrum.
With the constraint retained, a closed moment region containing
its ordinary reference is incompatible with a right contact
throughout \([.892,.9201]\), with a slope margin greater than
\(.0007\). The region uses measured angular masses and Hermite
weights in addition to the radial information. It does not cover
the whole four-coordinate D900 ray.

## A formal obstruction preserving the full covariance

Take the 13-knot [rational width and twist profile](three_cell_d900_angular_radial_localization_0920.json).
Interpolate in survival coordinate \(y=e^{-|x|^2/2}\).
The widths have exactly balanced trapezoidal integrals.
At each radius take consecutive arcs with starting angle
\(2\pi(p_3-p_1)/3+2\pi\tau(y)\), where \(\tau\) is the
interpolated twist in turns. The exact ordinary reference has
physical D900 probe pairs near
\[
            (.21799976,.10999988),\qquad (.10100130,.05200067).
\]
Its Gaussian cluster perimeter \(P\) lies in
\((.89444,.89486)\), below the right-contact ceiling at .920.
The directed perimeter integral uses the three separate
boundary slopes of this realization.

Write \(W_{m,\ell}\) for the angular frequency-\(\ell\)
weight in Hermite degree \(m\), and \(U_\ell=\sum_m W_{m,\ell}\).
Keep the entire radial field, the actual degree-one and
degree-two angular blocks, and the actual degree-three
frequency-one block. In particular every vector in (CF1)
is unchanged, for each label, and the ordinary widths that
supply its caps are unchanged. Keep every angular frequency's
matrix of labelled inner products, including its part already
used by those fixed blocks.
[Earlier conditional covariance (CF1)](THREE_CELL_D900_CYCLIC_FREQUENCY_OBSTRUCTION_0920.md#one-missing-constraint-from-the-common-angular-field).

Allocate the remaining angular Gram matrices as follows.

| Frequency | Remaining total Hermite degrees |
| --- | --- |
| 1 | Proportion \(\theta\) at degree 5 and the rest at degree 117 |
| 2 | Degree 4 |
| 3 | Degree 3 |
| 4 | Degree 4 |
| \(\ell\ge5\) | \(\ell+2\lfloor(c\ell^2-\ell)/2\rfloor\), with \(c=(2\pi P/3)^2\) |

An omitted per-frequency Gram is positive semidefinite on
the centered label plane. Each listed block has real dimension
two in that frequency, so it admits a Gram factor. This
construction therefore retains all the angular Gram matrices
and every cyclic and antipodal projection. At \(r=.920\) the
formal energy is affine in \(\theta\), with coefficient
\[
    (r^5-r^{117})(U_1-W_{1,1}-W_{3,1}).
\]
The two endpoint energies strictly straddle \(S_r(T)\).
At equality the directed split is between
\(.55689714905\) and \(.55689714907\), and
\(r(S'_r(T)-\mathscr S'_r)>.0008\) for the resulting formal
stability function \(\mathscr S\).

This same function satisfies every lower anchor in \((0,.892]\)
and every upper anchor in \((.920,1)\). It satisfies the
finite-rate perimeter inequality
\[
                  1-\mathscr S_r<\sqrt{2/\pi}\,P\arccos r
                      \qquad(0<r<1)
\]
and its endpoint disagreement coefficient is exactly
\(2P/\sqrt\pi\) in the \(\sqrt{1-r}\) scale. The full labelled
conditional covariance test therefore does not imply the
[oriented Gram region](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md#a-coupled-covariance-and-labelled-gram-bound)
from the four D900 coordinates and the contact and anchor tests.
For instance this reference has \(W_{1,1}>.28162\), above
that region's cap .265. The completion is spectral.
There is no assertion that it satisfies a score-winner equation
or that its assigned Hermite coefficients have an ordinary
realization.

### Directed covers and the endpoint

The compact comparisons use the first 64 angular masses,
the full fixed low angular blocks and the radial weights up
to degree 256. The radial remainder is bounded by its
Parseval mass times its largest possible spectral weight.
The degree of each retained angular factor is enclosed
using the directed interval for \(c\); omitted angular
frequencies use the smallest allowed remaining degree.
The replay proves the lower anchors by a small-rate direct
bound followed by 53 slabs. On the right it uses eight
derivative slabs starting at equality and then 158 energy
slabs to .9996. For the perimeter inequality it uses the
constant weight up to .5 and 26 slabs up to .9996.

Beyond .9996 use the same summation-by-parts and theta-kernel
comparisons as in the
[earlier calibrated completion](THREE_CELL_D900_CYCLIC_FREQUENCY_OBSTRUCTION_0920.md#all-conditional-upper-anchors).
Here \(c>3.48\), so the rounded degrees are at least
\((17/5)\ell^2\) for \(\ell\ge5\). The integral of the number
of labels with widths in \([.07,.93]\) is greater than 2.59.
For \(b=(17/5)(1-r)\) this gives lower disagreement
\[
       \frac{2.59}{\pi^2}[\sqrt{\pi b}-b(5+\csc(.07\pi))]
       >.686\sqrt{1-r} .
\]
The simplex upper is below \(.679\sqrt{1-r}\) on this last
interval. The Fourier sine-squared masses have bounded
partial-sum deviation of \(\ell^2 U_\ell\) from \(3/\pi^2\),
by geometric summation since all widths are bounded away
from 0 and 1. This gives the same endpoint limit after
calibrating \(c\).

For the finite-rate perimeter inequality, write \(q=-\log r\).
Relative to the ideal angular degrees \(c\ell^2\), the
low blocks with degree \(m<c\ell^2\) save at least
\(q e^{-16c/2000}(c\ell^2-m)\) times their mass. The two
remaining frequency-one blocks at degrees 5 and 117 cost
at most \(q(m-c)\) times their respective masses. The radial
field costs at most its Dirichlet integral times \(q\).
The net directed saving exceeds \(.1966q\). This absorbs
the \(q/10\) theta-sum error and the \(q/20\) conversion
from \(\sqrt{2q}\) to \(\arccos r\), as in the
[finite-rate perimeter comparison](THREE_CELL_D900_CYCLIC_FREQUENCY_OBSTRUCTION_0920.md#perimeter-compatibility-of-the-formal-spectrum).

## The radial localization constraint

Let \(a_{i,\ell}(t)\) be the actual complex angular
coefficient of label \(i\) at radius \(t=|x|^2/2\), and
write \(d\nu(t)=e^{-t}dt\). For any frequency \(\ell>0\),
\(|a_{i,\ell}(t)|\le \sin(\pi p_i(t))/\pi\).
The angle-multiplication map on the circle sends the
indicator to a fractional density of the same mass.
Selecting the largest cosine values proves the bound.
Since \(\sum_i p_i=1\),
\[
 \sum_i\sin^2(\pi p_i)
 =2+2\prod_i\cos(\pi p_i)\le 9/4 .
\]
When one cosine is nonpositive the product is nonpositive;
otherwise use concavity of \(\log\cos\) and the angle sum.
Thus the joint angular tail norm from \(t\ge T\) is bounded
by \(V(T)=9e^{-T}/(2\pi^2)\).

Let \(\phi_{\ell,j}\) be any normalized radial Hermite factor
in frequency \(\ell\), and let \(k=\int_T^\infty
|\phi_{\ell,j}|^2\,d\nu\). For the mass
\(H=2\int_T^\infty\sum_i|a_{i,\ell}|^2\,d\nu\)
in that tail, Cauchy–Schwarz on the two radial pieces gives
\[
 W_{\ell+2j,\ell}
       \le \big(\sqrt{(U_\ell-H)(1-k)}+\sqrt{H k}\big)^2.
\]
The upper expression increases up to \(H=kU_\ell\)
and decreases afterward, so
\[
 W_{\ell+2j,\ell}
       \le F_{\ell,j,T}(U_\ell)
       :=\big(\sqrt{(U_\ell-\eta)(1-k)}+\sqrt{\eta k}\big)^2,
 \qquad \eta=\min\{V(T),kU_\ell\}.                              \tag{AL1}
\]
The use of the same \(U_\ell\) in both pieces matters.
The function \(F_{\ell,j,T}\) is nondecreasing. At the
lowest angular degree \(j=0\),
\(k=e^{-T}\sum_{a=0}^\ell T^a/a!\).
With the exact reference masses, frequency three with
\(T=11/2\) loses more than .00179 of the formal allocation
to degree three and frequency four with \(T=6\) loses
more than .00169 to degree four.

## A closed observed-moment region

Use the following upper observations and the finite signed
radial lower observation.

| Quantity | Upper bound |
| --- | ---: |
| \(W_{1,1}\) | .28172 |
| \(W_{2,2}\) | .01164 |
| \(W_{3,1}\) | .03950 |
| \(U_2\) | .05960 |
| \(U_3\) | .03442 |
| \(U_4\) | .01822 |

Require
\[
  R_r:=\sum_{m=2,4,\ldots,32}(m-5)r^m W_{m,0}
      \ge -.1073-\frac{.9201-r}{3}.
\]
All observations hold for the ordinary reference throughout
\([.892,.9201]\). This region allows changes to all
coefficients that respect the tabulated bounds.
For value contact, multiplying the derivative by \(r\)
and subtracting five times the known stability gives
\[
\begin{aligned}
 r(S'_r(A)-S'_r(T))\ \ge{}&
 5(S_r(T)-1/3)-rS'_r(T)+R_r
 -4r W_{1,1}-(3r^2-r^4)W_{2,2}\\
 &-2r^3(W_{3,1}+F_{3,0,11/2}(U_3))
      -r^4(U_2+F_{4,0,6}(U_4)).
\end{aligned}
\]
All other angular contributions from degree at least five
are nonnegative. At degree four the frequency-two weight
is charged against the same residual \(U_2-W_{2,2}\).
Substituting the observations gives a directed lower bound
on the slope excess greater than \(.0007\) on 5,620 closed slabs
covering the entire band. With the exact observed data
it exceeds \(.0018\) on the same band. This is a
right-contact exclusion, rather than a direct extension
of the unconditional simplex optimality endpoint.


## Joint clipping with the full circle Parseval bound

The two-piece estimate (AL1) can be tightened by using the
pointwise cap continuously, and then coupling frequencies
three and four on the same radial tail. For \(\ell\ge1\) set
\[
  g_\ell(t)=\sqrt{2\sum_i |a_{i,\ell}(t)|^2},\qquad
  c=\frac{3}{\sqrt2\pi},\qquad
  \phi_\ell(t)=\frac{t^{\ell/2}}{\sqrt{\ell!}}.
\]
We have \(g_\ell\le c\),
\(\int g_\ell^2\,d\nu=U_\ell\), and
\(\sum_{\ell\ge1}g_\ell(t)^2=1-\sum_i p_i(t)^2\le2/3\).
The last identity is circular Parseval for the same three
ordinary labels. Minkowski's inequality in labelled
coefficient space gives
\[
                \sqrt{W_{\ell,\ell}}\le J_\ell:=
                         \int \phi_\ell\,g_\ell\,d\nu .
\]

For a proposed upper \(U_\ell\le u_\ell\), choose \(T_\ell>0\)
and a clipped comparison
\[
 g_\ell^*(t)=c\min(1,(t/T_\ell)^{\ell/2}),\qquad
 \lambda_\ell=\frac{T_\ell^{\ell/2}}{2c\sqrt{\ell!}}.
\]
Its norm and its projection \(L_\ell\) are
\[
 c^2\bigl[T_\ell^{-\ell}\gamma(1+\ell,T_\ell)+e^{-T_\ell}\bigr],
 \qquad
 L_\ell=\frac{c}{\sqrt{\ell!}}\left[
     T_\ell^{-\ell/2}\gamma(1+\ell,T_\ell)
                   +\Gamma(1+\ell/2,T_\ell)\right].
\]
Here \(\gamma,\Gamma\) are the lower and upper incomplete
gamma integrals. Take \(T_\ell\) so the displayed squared
norm is at least \(u_\ell\). Pointwise \(g_\ell^*\) maximizes
\(\phi_\ell v-\lambda_\ell v^2\) for \(0\le v\le c\).
Expansion at that maximizer, followed by the norm
inequality, gives
\[
               L_\ell-J_\ell
               \ge\lambda_\ell\int|g_\ell-g_\ell^*|^2\,d\nu .
\]
Above \(T_*=\max(T_3,T_4)\), both clipped values equal \(c\).
The pair \((g_3,g_4)\) there has norm at most \(\sqrt{2/3}\).
Consequently for any \(b_3,b_4\ge0\),
\[
 \sum_{\ell=3,4}b_\ell W_{\ell,\ell}
 \le\sum_{\ell=3,4} b_\ell L_\ell^2
  -\min_{\ell=3,4}(b_\ell L_\ell)\min_{\ell=3,4}\lambda_\ell
        \,e^{-T_*}(\sqrt2c-\sqrt{2/3})^2.                       \tag{AL2}
\]
Indeed \(L_\ell^2-J_\ell^2\ge L_\ell(L_\ell-J_\ell)\).
The last debit uses the shared Parseval norm, so it remains
valid when the two harmonics are not in phase.

Enlarge the six upper observations in the preceding table,
in the same order, to
\[
        (.28177,\ .01169,\ .03955,\ .05980,\ .03465,\ .01845)
\]
and retain the same rate-dependent radial lower observation.
Use \(T_3=3.888\), \(T_4=4.42\), with
\(b_3=2r^3,\ b_4=r^4\) in (AL2). The checker verifies the
full width-independent caps and the common tail debit,
then inserts the resulting upper in the signed slope test.
The margin exceeds \(.0009\) on all \(5{,}640\) closed slabs of
\([.892,.9202]\). The same ordinary reference respects all
the enlarged observations. This excludes a larger complete
moment region over a larger rate interval.

    .venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_angular_radial_localization_0920.py

[Directed replay](check_three_cell_d900_angular_radial_localization_0920.py) ·
[Exact rational width and twist packet](three_cell_d900_angular_radial_localization_0920.json).
