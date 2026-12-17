# Where the centred-arc comparison stops for three cells

This is a floating-point diagnostic. It proves nothing and changes no interval in
[the three-cell coverage](THREE_CELL_COVERAGE.md).

The lower unrestricted interval \(0<r\le373/400\) bounds the gain of a planar maximizer by
\(X_r\), the gain of three independently centred arcs over the tripod, and shows \(X_r<0\)
at positive energy ([AR3–AR4](THREE_CELL_ADAPTIVE_ROUNDING.md)). Wu and Peng give a balanced
radial profile with \(X_r>0\) for every \(.99997\le r<1\), by a perimeter argument
([endpoint note in their repository](https://github.com/zxcipo753/gaussian-three-cell-noise-stability),
commit `e64aef4`, file `endpoint/ENDPOINT.md`). Their statement was read, not audited.

## The profile

With physical Gaussian radius \(y\) and a core radius \(R>0\),
\[
 p_1(y)=C(1-R/y)_+,\qquad p_2=p_3=(1-p_1)/2,\qquad
 C^{-1}=3\Big(e^{-R^2/2}-R\int_R^\infty e^{-t^2/2}dt\Big).
\]
Each label has mass \(1/3\). The first label is absent on the disk of radius \(R\).
The canonical tiling puts label 1 on the arc centred at angle zero and labels 2 and 3
on the two adjacent arcs.

## Values

Agreement minus tripod agreement, from the [script](check_three_cell_centred_arc_ceiling.py).

| \(r\) | centred, \(R=.01\) | centred, \(R=.02\) | centred, \(R=.03\) | tiled, \(R=.02\) |
|---|---:|---:|---:|---:|
| .7 | | \(-1.6573\cdot10^{-5}\) | | \(-2.5396\cdot10^{-5}\) |
| .85 | | \(-1.2072\cdot10^{-5}\) | | \(-2.4104\cdot10^{-5}\) |
| .9325 | \(-1.19\cdot10^{-6}\) | \(-4.70\cdot10^{-6}\) | \(-1.06\cdot10^{-5}\) | |
| .95 | \(-5.2\cdot10^{-7}\) | \(-2.027\cdot10^{-6}\) | \(-4.65\cdot10^{-6}\) | \(-1.7352\cdot10^{-5}\) |
| .96 | \(-4.4\cdot10^{-8}\) | \(-1.6\cdot10^{-7}\) | \(-5.4\cdot10^{-7}\) | |
| .9625 | \(+8.8\cdot10^{-8}\) | \(+3.5\cdot10^{-7}\) | \(+6.0\cdot10^{-7}\) | \(-1.554\cdot10^{-5}\) |
| .965 | \(+2.3\cdot10^{-7}\) | \(+8.9\cdot10^{-7}\) | \(+1.8\cdot10^{-6}\) | |
| .97 | | \(+2.05\cdot10^{-6}\) | | \(-1.4205\cdot10^{-5}\) |
| .98 | | \(+4.80\cdot10^{-6}\) | | \(-1.1972\cdot10^{-5}\) |
| .99 | | \(+8.41\cdot10^{-6}\) | | \(-8.786\cdot10^{-6}\) |
| .995 | | \(+1.07\cdot10^{-5}\) | | \(-6.359\cdot10^{-6}\) |

The rows at .7, .85 and .95 agree with the values printed in the Wu–Peng endpoint note for
\(R=.02\) to the digits shown. The quadrature reproduces the closed tripod value to
\(10^{-10}\) or better in every row.

## Reading

* For small \(R\) both gains scale like \(R^2\). The centred coefficient changes sign between
  \(r=.96\) and \(r=.9625\), at the same place for \(R=.005,.01,.02,.03\).
* If these signs are confirmed with directed rounding, no proof that first passes to \(X_r\)
  can reach beyond about \(.961\). Other profiles could lower this further.
* The tiled gain of the same profile stays negative through \(.995\). Its coefficient is
  about \(-.156\sqrt{1-r^2}\,R^2\) on \([.98,.995]\).
* At \(.9325\) the centred gain is negative, as AR4 requires.

Thus the part of the [open interval](THREE_CELL_COVERAGE.md#unrestricted-intervals) above
about \(.961\) needs a comparison that retains the common tiling of each circle, or a method
of a different kind. A pairwise two-radius bound by connected-arc tilings is false for
fragmented slices, by the example in the same endpoint note, so such a comparison must also
charge fragmentation through the self-interactions.

## Three bands

On this evidence the open interval splits as follows.

| Correlations | What can reach it |
|---|---|
| \(.9335\) to about \(.961\) | The centred-arc comparison with new certificates, as in [RF2 and RF4](THREE_CELL_REFINED_WIDTHS.md) for \([.9325,.9335]\). Its margin tends to zero at the top. |
| about \(.961\) to about \(.99997\) | Nothing at present. The noise width \(\sqrt{1-r^2}\) runs from \(.28\) down to \(.008\). |
| \(.99997\) up to the proved terminal interval | The small-noise junction arguments, stated for \(\sqrt{1-r^2}\le.008\). |

The two existing methods therefore cannot meet, whatever constants are tuned. The middle band needs
a new comparison.

## Approaches tried for the middle band that fail

Record of 15 December 2026. Do not repeat these as they stand.

1. **A pairwise two-radius bound by connected-arc tilings.** False. At fractions
   \((0,\tfrac12,\tfrac12)\) and \((\tfrac12,\tfrac14,\tfrac14)\), two semicircles against two
   quarter-arcs with a split complement attain the separately aligned sum, which exceeds the tiled
   value. This is the fragmented example of the Wu–Peng endpoint note.
2. **Ordered two-point rearrangement of the three labels.** Fails already on four points. For a
   reflection with kernel values \(k_+\ge k_-\) on equal and opposite sides, labels \(\{1,2\}\) on
   one orbit and \(\{2,3\}\) on another agree with weight \(k_-\) when both orbits are sorted and
   with weight \(k_+\) when one is reversed. The cyclic structure of three labels admits no order
   for which sorting increases agreement.
3. **Charging the gain over tilings to the fragmentation of the same circles.** Let the gain be
   the excess of \(\sum_i\langle1_{E_i},k_a*1_{F_i}\rangle\) over its maximum on pairs of connected
   three-arc tilings of the same masses, and the deficit the shortfall of the self-interactions of
   \(E\) and \(F\) from those of single arcs. Take \(E\) with labels 1 and 2 on two half circles and
   \(F\) equal to label 0 except for two specks of labels 1 and 2, each of mass \(m\), at the centres
   of those half circles. The [second script](check_three_cell_fragmentation_charge.py) gives gain
   about \(.95m\) and deficit about \(4.8\sqrt a\,m^2\) for \(a=5,20,80\), stable from 120 to 960
   cells. The ratio is unbounded as \(m\to0\). A connected tiling must place the two specks next
   to each other, on a boundary of \(E\), while a small hole in a long arc changes its
   self-interaction only at second order. A heuristic search over pairs of partitions found the same
   configuration. The search itself did not converge on a 240-cell circle and is not evidence.
4. **Measuring each slice against the tripod score.** The speck configuration loses heavily against
   the tripod because one circle lacks a label that fills the other. The exact identity
   \(S_r(A)-S_r(T)=2\langle e,P_rh\rangle+\langle e,P_re\rangle\), with \(e=1_A-1_T\) and nonpositive
   linear term, expresses this. Bounding the quadratic term by the linear one for all \(e\) is the
   conjecture itself and gives no reduction.
5. **Extending the centred-arc certificates far beyond \(.9325\).** Capped near \(.961\) by the table
   above. The optimizer that produced the stored certificates is not in the repository.
6. **Tuning constants in the small-noise chain.** Each of the last four notes gained a factor of
   about \(2.5\) in \(\sqrt{1-r^2}\), ending at \(.0001\) under two comparisons that are not
   established at an arbitrary maximizer ([PPR3](THREE_CELL_PRINCIPAL_PATHS.md)). Its hypotheses
   are small-noise statements and cannot reach the middle band.

7. **Riesz rearrangement of other label combinations.** For a tight frame \(u^\alpha\) of
   \(\mathbb R^3\), agreement is \(\sum_\alpha\langle f_\alpha,k*f'_\alpha\rangle\) with
   \(f_\alpha=\sum_iu^\alpha_i1_{E_i}\), and each term is at most its value on the decreasing
   rearrangements. The coordinate frame is the centred-arc bound. A vector with three distinct
   entries puts its middle label on two flanking pieces, which is not the tripod. For example the
   frame \((1,1,1)/\sqrt3,(0,1,-1)/\sqrt2,(2,-1,-1)/\sqrt6\) gives at masses \(1/3\) the value
   \(3L+(Y-X)\), where \(L,Y,X\) are the interactions of a third-arc with itself, with an adjacent
   third-arc and with the opposite third-arc, and \(Y>X\). Thus every such bound other than the
   centred-arc one exceeds the tiled value by a fixed amount at balanced masses. Their pairwise
   minimum with the centred-arc bound is the centred-arc bound near balanced masses. At
   \((0,\tfrac12,\tfrac12)\) against \((\tfrac13,\tfrac13,\tfrac13)\) the two coincide.
8. **Any bound depending only on the two mass vectors of a pair of circles.** The best such bound
   is the supremum \(T^*_a(p,q)\) over all pairs of tilings. Alternating exact best responses from
   fragmented starts ([third script](check_three_cell_pairwise_tiling_value.py), 240 cells) find
   pairs with four arcs that beat every connected pair:

   | \(a\) | \(p\) | \(q\) | centred minus connected | fragmented minus connected |
   |---|---|---|---:|---:|
   | 5, 20 | \((\tfrac13,\tfrac13,\tfrac13)\) | \((.3,.35,.35)\) | \(7.5\cdot10^{-4},\ 1.5\cdot10^{-3}\) | \(0\) |
   | 80 | same | same | \(2.76\cdot10^{-3}\) | \(3.4\cdot10^{-4}\) |
   | 20 | \((\tfrac13,\tfrac13,\tfrac13)\) | \((.25,.375,.375)\) | \(8.0\cdot10^{-3}\) | \(2.6\cdot10^{-3}\) |
   | 80 | \((.25,.375,.375)\) | \((\tfrac16,\tfrac5{12},\tfrac5{12})\) | \(1.01\cdot10^{-2}\) | \(8.5\cdot10^{-3}\) |
   | 80 | \((.3,.3,.4)\) | \((.4,.35,.25)\) | \(1.29\cdot10^{-2}\) | \(1.27\cdot10^{-2}\) |
   | 5, 20, 80 | \((0,\tfrac12,\tfrac12)\) | \((.3,.35,.35)\) | all of it | all of it |

   So \(T^*\) returns to the centred-arc value once the mass difference exceeds the angular kernel
   width \(a^{-1/2}\), and already recovers an eighth of the loss when the difference is \(.15\)
   widths. The connected value of the Wu–Peng endpoint note is the sharp pairwise value at most
   when \(|p-q|\sqrt a\) is small, and that is not proved. A profile with a radial jump makes every
   pairwise bound as weak as the centred-arc bound there. The search is local, so \(T^*\) may be
   larger still.

Items 1, 3, 7 and 8 together say that the tiling cannot be retained by any estimate made one pair
of circles at a time. What limits a genuine competitor is that one slice faces all other radii
at once.

## A candidate that passes its first test: a few exact angular modes

This is a lead, not a result. For each pair of radii write
\(k_a=h+g\) with \(g=\sum_{m=1}^M\mu_m\cos m\theta\) and \(h\) even and decreasing on \([0,\pi]\).
Riesz applies to \(h\), and the \(g\) part is kept exactly:
\[
 \sum_i\langle1_{E_i},k_a*1_{F_i}\rangle\le
 \sum_i\Lambda_h(p_i,q_i)+\sum_{m\le M}\mu_m\operatorname{Re}\sum_i c_{i,m}(E)\overline{c_{i,m}(F)},
\]
where \(\Lambda_h\) is the centred-arc value and \(c_{i,m}\) are Fourier coefficients. This is valid
for every such splitting, and it uses all radii through the same coefficients \(c_{i,m}(r)\), which
satisfy \(\sum_ic_{i,m}=0\) for \(m\ge1\). For \(M=1\) the largest admissible coefficient is
\(\mu_1=ae^{-2a}\) in the normalization \(k_a=e^{a(\cos\theta-1)}\).

The [fourth script](check_three_cell_low_mode_budget.py) chooses \(\mu(a)\) by a linear program
and evaluates the right side **at the canonical tiling of the profile above**. A proof would
instead need its supremum over all admissible coefficients and all profiles.

| \(r\) | \(R\) | centred | \(M=1\) | \(M=2\) | \(M=4\) | tiled |
|---|---|---:|---:|---:|---:|---:|
| .9625 | .02 | \(+3.5\cdot10^{-7}\) | \(-4.8\cdot10^{-6}\) | \(-1.08\cdot10^{-5}\) | \(-1.37\cdot10^{-5}\) | \(-1.55\cdot10^{-5}\) |
| .98 | .02 | \(+4.8\cdot10^{-6}\) | \(-1.5\cdot10^{-7}\) | \(-6.2\cdot10^{-6}\) | \(-9.4\cdot10^{-6}\) | \(-1.20\cdot10^{-5}\) |
| .99 | .02 | \(+8.4\cdot10^{-6}\) | \(+3.9\cdot10^{-6}\) | \(-2.1\cdot10^{-6}\) | \(-5.5\cdot10^{-6}\) | \(-8.8\cdot10^{-6}\) |
| .995 | .005 | \(+7.5\cdot10^{-7}\) | \(+4.1\cdot10^{-7}\) | \(+2.8\cdot10^{-8}\) | \(-1.7\cdot10^{-7}\) | \(-4.0\cdot10^{-7}\) |
| .995 | .1 | \(+1.02\cdot10^{-4}\) | \(+9.2\cdot10^{-5}\) | \(+5.8\cdot10^{-5}\) | \(-8\cdot10^{-6}\) | \(-1.55\cdot10^{-4}\) |

At \(R=.3\) the centred value is already negative at \(.98\) and \(.995\). So for this family
between one and four exact modes suffice through \(.995\), far fewer than the \(\sqrt a\) that the
kernel width suggests. The reason is that the false gain comes from pairs with one small radius,
where \(a=rxy/(1-r^2)\) is small.

### OM1. The one-mode inequality

This statement has a complete proof here. It has not been reviewed and is not a graph claim.

Let the circle have total length one, \(a>0\) and \(k_a(\theta)=e^{a\cos2\pi\theta}\). For
measurable \(E,F\) of lengths \(p,q\) put \(c_E=\int_Ee^{2\pi i\theta}d\theta\) and
\(s(p)=\sin(\pi p)/\pi\). Then \(|c_E|\le s(p)\), and
\[
 \langle1_E,k_a*1_F\rangle\le\langle1_{E^*},k_a*1_{F^*}\rangle
       -ae^{-a}\big[s(p)s(q)-\operatorname{Re}c_E\overline{c_F}\big],
\]
where \(E^*,F^*\) are arcs of the same lengths with a common centre. The bracket is nonnegative.

*Proof.* Put \(h=k_a-ae^{-a}\cos2\pi\theta\). In the variable \(\phi=2\pi\theta\),
\(h'(\phi)=-\sin\phi\,(ae^{a\cos\phi}-ae^{-a})\le0\) on \([0,\pi]\), and \(h\) is even. So \(h\) is
symmetrically decreasing, and the circular rearrangement inequality of
[Baernstein and Taylor](https://doi.org/10.1215/S0012-7094-76-04321-5) gives
\(\langle1_E,h*1_F\rangle\le\langle1_{E^*},h*1_{F^*}\rangle\). Also
\(\langle1_E,\cos(2\pi\cdot)*1_F\rangle=\operatorname{Re}c_E\overline{c_F}\). For the arcs this is
\(s(p)s(q)\). The bound \(|c_E|\le s(p)\) is the bathtub principle applied to
\(\operatorname{Re}(e^{-i\alpha}e^{2\pi i\theta})\). Add the two parts. \(\square\)

For two three-label tilings \(E,F\) of the circle, summing over labels gives
\[
 \sum_i\langle1_{E_i},k_a*1_{F_i}\rangle\le\sum_i\langle1_{E_i^*},k_a*1_{F_i^*}\rangle
   -ae^{-a}\sum_i\big[s(p_i)s(q_i)-\operatorname{Re}c_{E_i}\overline{c_{F_i}}\big],
 \qquad \sum_ic_{E_i}=\sum_ic_{F_i}=0 .
\]
Integrating over pairs of radii of a planar partition, with the positive radial weight of the
noise operator, bounds its gain over the tripod by the functional \(B\) below. The vectors
\(c_i(y)\) of one circle are the same against every other radius. What is **not** proved is that
\(\sup B<0\) at any correlation.

**One mode, maximized.** With \(M=1\), \(G=W\,ae^{-2a}\) and \(s_i=\sin(\pi p_i)/\pi\), the bound is
\[
 B(p,c)=X(p)-\sum_i\langle s_i,Gs_i\rangle+\sum_i\operatorname{Re}\langle c_i,G\bar c_i\rangle,
 \qquad \sum_ic_i(y)=0,\quad |c_i(y)|\le s_i(y),
\]
where \(X(p)\) is the centred-arc value. The [fifth script](check_three_cell_one_mode_ascent.py)
maximizes over \(c\) by repeated linear maximization, which at each radius is a weighted
Fermat point problem, and then moves \(p\) uphill.

* For the profile above with \(R=.02\), six starts for \(c\) (the canonical tiling, three random,
  two nearly aligned) reach the same maximum, equal to the canonical value:
  \(-4.82\cdot10^{-6}\) at \(.9625\), \(-3.05\cdot10^{-6}\) at \(.97\), \(-1.5\cdot10^{-7}\) at \(.98\).
* Free ascent in \(p\) for 150 steps raises \(B\) to \(-1.9\cdot10^{-6}\) at \(.9625\) and
  \(-1.8\cdot10^{-6}\) at \(.97\) while the profile contracts toward \(1/3\), where \(B=0\).
  This run is uninformative and should not be repeated without a normalization.
* Ascent at \(.97\) with the weighted \(L^2\) distance from \(1/3\) held at \(.01432\) stops
  after 119 steps at \(B=-2.82\cdot10^{-6}\), from \(-3.05\cdot10^{-6}\), with centred value
  \(+1.87\cdot10^{-6}\).

**Wider search.** The [sixth script](check_three_cell_one_mode_search.py) runs the fixed-distance
ascent to convergence from nineteen starts at each correlation: the profile above with
\(R=.02,.1\), label 1 removed inside radius \(.3\) or \(1\), and a ring, two shapes with unequal
second and third labels, a two-scale core shape and a random smooth shape, each at weighted
\(L^2\) distance \(\delta=.01,.05,.2\) from \(1/3\). The largest value reached at each distance:

| \(r\) | \(\max B/\delta^2\), \(\delta=.01\) | \(\delta=.05\) | \(\delta=.2\) | centred value at the same profiles |
|---|---:|---:|---:|---|
| .9625 | \(-.0141\) | \(-.0212\) | \(-.0756\) | up to \(+1.0\cdot10^{-7}\) |
| .97 | \(-.0097\) | \(-.0158\) | \(-.0630\) | up to \(+1.0\cdot10^{-5}\) |
| .975 | \(-.0055\) | \(-.0100\) | \(-.0794\) | up to \(+3.0\cdot10^{-5}\) |
| .98 | \(+.0002\) | \(+.0007\) | \(-.0714\) | up to \(+5.1\cdot10^{-5}\) |

* At \(.9625,.97,.975\) all 57 runs end with \(B<0\). At \(\delta=.05\) four unrelated starts reach
  the same value to three digits (\(-2.49\cdot10^{-5}\) at \(.975\)), and the centred value there
  is positive.
* At \(.98\) eleven of nineteen runs end with \(B>0\). **One exact mode therefore stops between
  \(.975\) and \(.98\)**, as the centred-arc bound stops near \(.961\).
* The removed-label and \(\delta=.2\) starts are strongly negative for both bounds.

This is local ascent in floating point. It is evidence that the one-mode comparison could carry
a certificate on some interval above \(.9325\) and below about \(.975\), with margin
\(|B|/\delta^2\) of order \(.01\). It is not such a certificate.

### Both ceilings are second-variation thresholds at the tripod

Put \(d=1-r^2\), \(a=ryy'/d\) and
\[
 W(y,y')=\frac{yy'}d\exp\Big(-\frac{y^2+y'^2}{2(1+r)}-\frac{r(y-y')^2}{2d}\Big).
\]
For \(p=1/3+z\) the second-order part of the centred-arc value is \(\sum_iq_0(z_i)\) and that of the
one-mode bound is \(\sum_iq_{1/4}(z_i)\), where
\[
 q_t(f)=\langle f,N_tf\rangle-\int\ell_tf^2,\qquad
 N_t=W\big[\tfrac12(1+e^{-3a/2})+t\,ae^{-2a}\big],\qquad
 \ell_t(y)=\int\big(N_t-We^{-3a/2}\big)dy' .
\]
The first formula follows from \(\sum_m(2-\delta_{m0})I_m(a)\cos^2(\pi m/3)=\tfrac12(e^a+e^{-a/2})\).
For the second, two triangles with side lengths \(s(1/3+z_i)\) and \(s(1/3+z_i')\) can be aligned
only up to \(\tfrac18\sum_i(z_i-z_i')^2\) to second order, which adds \(\tfrac14ae^{-2a}\) to the
difference kernel and leaves the potential unchanged. This expansion was derived by hand. Its only
check is the agreement of thresholds below.

Let \(\lambda_t(r)\) be the supremum of \(\langle f,N_tf\rangle/\int\ell_tf^2\) over
\(\int f(y)ye^{-y^2/2}dy=0\). The form is negative definite exactly when \(\lambda_t<1\). The
[seventh script](check_three_cell_tripod_second_variation.py) gives:

| \(r\) | .7 | .9 | .9325 | .95 | .96 | .9625 | .97 | .975 | .98 | .985 | .99 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| \(\lambda_0\), centred | .7294 | .9374 | .9703 | .9879 | .9980 | 1.0006 | 1.0083 | 1.0137 | 1.0195 | 1.0257 | 1.0331 |
| \(\lambda_{1/4}\), one mode | .7024 | .9194 | .9530 | .9705 | .9804 | .9828 | .9901 | .9949 | .9998 | 1.0048 | 1.0101 |

A grid finer by \(5/3\) changes no digit shown. Thus \(\lambda_0\) crosses one between \(.96\) and
\(.9625\), where the profile table changes sign, and \(\lambda_{1/4}\) crosses near \(.98\), where
the ascent first finds \(B>0\). The top eigenfunction behaves like a constant minus a multiple of
\(1/y\), which is the shape of the Wu–Peng profile outside its core.

Consequences, all conditional on these floating-point values:

* The centred-arc method has spectral margin \(1-\lambda_0=.030\) at \(.9325\) and \(.012\) at
  \(.95\). Its certificates use \(.00005\) of it.
* The one-mode bound has margin \(.047\) at \(.9325\), \(.029\) at \(.95\), \(.020\) at \(.96\)
  and \(.010\) at \(.97\).
* A first rigorous target is \(\lambda_{1/4}(r)<1\), a weighted Poincaré inequality for two
  explicit kernels. It is a statement about the tripod alone and would move no interval.

An earlier version of this computation imposed the balance condition with weight \(\int W\,dy'\)
in place of \(ye^{-y^2/2}\). That gives \(\lambda_0\approx1.09\) at every rate and is wrong.

### Removing the mode vectors: the pairwise misalignment

The stored certificates of the lower interval bound a functional of the profile alone, with
pair terms that are tables in one label's deviation at each of two radii. The one-mode bound
contains a supremum over mode vectors. This section records what happens when that supremum is
relaxed pair by pair. Everything numerical here is floating point on a lattice.

For simplex triples \(p,p'\) put \(s_\ell=\sin(\pi p_\ell)/\pi\),
\(K(p)=\{c\in\mathbb C^3:\sum c_\ell=0,\ |c_\ell|\le s_\ell\}\) and
\[
 \Delta(p,p')=\sum_\ell s_\ell s'_\ell-\max_{c\in K(p),\,c'\in K(p')}\operatorname{Re}\sum_\ell c_\ell\bar c'_\ell\ \ge0 .
\]
Since \(G\ge0\), \(B(p,c)\le X(p)-\iint G\,\Delta(p(y),p(y'))\) for every admissible \(c\).

**PM1 (proved for full triangles).** Let \(\omega=e^{2\pi i/3}\), \(S=\sum s_\ell^2\),
\(\tau=\sum s_\ell^2\omega^\ell\). Write a zero-sum triple as
\(c_\ell=(\alpha\omega^\ell+\beta\omega^{-\ell})/\sqrt3\). Then
\(\sum c_\ell\bar c'_\ell=\alpha\bar\alpha'+\beta\bar\beta'\),
\(\sum|c_\ell|^2=|\alpha|^2+|\beta|^2\) and \(\sum|c_\ell|^2\omega^\ell=\alpha\bar\beta\).
If \(|c_\ell|=s_\ell\) and \(|c'_\ell|=s'_\ell\) for all \(\ell\), then
\[
 \sum s_\ell s'_\ell-\operatorname{Re}\sum c_\ell\bar c'_\ell
   \ \ge\ \frac{|\tau-\tau'|^2}{S+S'}-\tfrac12|s-s'|^2
   \ \ge\ \frac{|\tau-\tau'|^2}{6s_0^2}-\tfrac12|s-s'|^2,\qquad s_0=\frac{\sin(\pi/3)}\pi .
\]
Proof. The left side is \(\tfrac12|\alpha-\alpha'|^2+\tfrac12|\beta-\beta'|^2-\tfrac12|s-s'|^2\).
Also \(\tau-\tau'=(\alpha-\alpha')\bar\beta+\alpha'(\bar\beta-\bar\beta')\) and symmetrically with
the roles exchanged, so Cauchy–Schwarz and averaging the two bounds give
\(|\tau-\tau'|^2\le(|\alpha-\alpha'|^2+|\beta-\beta'|^2)(S+S')/2\). Finally
\(S=\pi^{-2}(\tfrac32-\tfrac12\sum\cos2\pi p_\ell)\le3s_0^2\). \(\square\)

For two full triangles of the same orientation, with \(a=|\alpha|\ge|\beta|\) and \(b=\tau/a\), the
best relative rotation gives exactly \(|aa'+b\bar b'|\). The set \(K(p)\) also has extreme points
with two full sides and one short side. PM1 is not proved for those.

The [lattice diagnostic](check_three_cell_pairwise_misalignment.py) with step \(1/36\) reports:

* \(\Delta/|p-p'|^2\) lies in \([.108,.133]\) for deviations at most \(.06\), in \([.040,.155]\)
  for deviations at most \(.2\), and reaches zero on the whole simplex. This confirms the
  second-order value \(1/8\) used above independently of the hand expansion;
* \(\Delta\) equals the full-triangle value for deviations at most \(.12\) and is smaller by up to
  \(.17|p-p'|^2\) elsewhere;
* \(\Delta=0\) whenever the same label is absent from both triples. Hence **no nonnegative
  label-separable function** \(\sum_\ell\delta(p_\ell,p'_\ell)\) other than zero lies below \(\Delta\);
* the last expression of PM1 lies below the computed \(\Delta\) at all 246,753 pairs, short
  sides included. It lies in \([.104,.129]|p-p'|^2\) for deviations at most \(.06\) and falls to
  \(-.114\).

The [lift search](check_three_cell_one_mode_lifts.py) then gave the following.

| Lift | Outcome |
|---|---|
| \(\tfrac18|p-p'|^2\) minus a label-separable charge \(\psi(p_\ell)+\psi(p'_\ell)\), least charge by linear programming | Fails. The charge exceeds the quadratic term for deviations below \(-.08\). At \(.96\) nine of ten runs end positive, although the centred value is negative there. |
| Last expression of PM1, label-separable features, all radii | Fails. Positive at norm \(.05\) at \(.96\) (\(+2.2\cdot10^{-5}\), centred \(-2.7\cdot10^{-5}\)). The false gain sits where a label vanishes and the expression is negative. |
| The same on radii \(\ge.1\) only, which is valid because \(\Delta\ge0\) | Fails beyond the centred ceiling. One of twelve runs positive at \(.9625\), nine of twelve at \(.97\). With radii \(\ge.05\), six of twelve at \(.9625\). |
| \(X(p)+\iint G(|aa'+b\bar b'|-s\cdot s')\), explicit and with no mode vectors | Agrees with the ascent over mode vectors to three digits at norms up to \(.05\). All 36 runs at \(.9625,.97,.975\) end negative and 5 of 12 at \(.98\) end positive. At norm \(.1\) it is up to 5% **below** the ascent value, so it is not an upper bound there. Short sides are needed. |

Consequences for a certificate in the style of the lower interval:

* the pairwise relaxation loses nothing visible. The whole one-mode benefit is a function of
  the two triples at each pair of radii;
* that function is not a sum over labels, and every label-separable replacement tried loses
  the benefit beyond \(.9625\). The stored format, with one scalar state per label in the pair
  test, therefore cannot be reused by changing its tables. A pair test whose states are
  triples, or features of triples such as \((a,b)\), has not been designed;
* these lifts should not be repeated as they stand.

### A certificate design: two scalar channels

This design keeps every pair term a product of scalar states, as in the stored certificates,
and moves the coupling of the three labels into the test at a single radius. CH1 and CH2 are
proved here. They are unreviewed and are not graph claims. No certificate has been built.

**CH1 (two channels).** Let \(c\) be admissible: measurable, \(\sum_\ell c_\ell(y)=0\) and
\(|c_\ell(y)|\le s_\ell(y)\). Put
\(\alpha=\tfrac1{\sqrt3}\sum_\ell c_\ell\omega^{-\ell}\), \(\beta=\tfrac1{\sqrt3}\sum_\ell c_\ell\omega^{\ell}\),
\(u=|\alpha|\), \(v=|\beta|\), \(g(y)=\int G(y,y')dy'\) and \(D_G(f)=\tfrac12\iint G\,(f-f')^2\). Then
\[
 B(p,c)\ \le\ X(p)+\sum_\ell D_G(s_\ell)-D_G(u)-D_G(v)-\int g\,\Big(\sum_\ell s_\ell^2-u^2-v^2\Big),
\]
and the last integrand is nonnegative. At each radius \((u,v)\) lies in
\[
 A(P)=\Big\{(u,v)\ge0:\ \exists\psi\ \ u^2+v^2+2uv\cos(\psi-2\pi\ell/3)\le3s_\ell^2,\ \ell=0,1,2\Big\}.
\]
Proof. \(c_\ell=(\alpha\omega^\ell+\beta\omega^{-\ell})/\sqrt3\), so
\(\sum_\ell c_\ell\bar c'_\ell=\alpha\bar\alpha'+\beta\bar\beta'\) and
\(3|c_\ell|^2=u^2+v^2+2\operatorname{Re}(\alpha\bar\beta\omega^{2\ell})\). As \(G\ge0\),
\(\operatorname{Re}\sum_\ell\langle c_\ell,G\bar c_\ell\rangle\le\langle u,Gu\rangle+\langle v,Gv\rangle\).
Insert this in \(B=X-\sum_\ell\langle s_\ell,Gs_\ell\rangle+\operatorname{Re}\sum_\ell\langle c_\ell,G\bar c_\ell\rangle\)
and use \(\langle f,Gf\rangle=\int gf^2-D_G(f)\). \(\square\)

No assumption on the triangles is made, so short sides are covered. For a full triangle
\((u,v)=(a,|b|)\) with \(a^2+|b|^2=\sum s_\ell^2\) and \(a|b|=|\tau|\). The only loss against the
pairwise relaxation is the replacement of \(\operatorname{Re}b\bar b'\) by \(|b||b'|\).

**CH2 (unary form).** For positive functions \(\theta_u,\theta_v\) put
\(\eta_u=(G\theta_u)/\theta_u\) and \(\eta_v=(G\theta_v)/\theta_v\). Then
\[
 B(p,c)\le X(p)-\sum_\ell\langle s_\ell,Gs_\ell\rangle+\int\big(\eta_uu^2+\eta_vv^2\big).
\]
Proof. \(G(y,y')u u'\le\tfrac12G(y,y')\big(\tfrac{\theta'}{\theta}u^2+\tfrac{\theta}{\theta'}u'^2\big)\). \(\square\)

A certificate in this design would consist of the following.

1. The three label tables of the stored format with \(-G\,s(x)s(w)\) added to the pair
   coefficient. This is exact and stays label by label.
2. Two channel tables for \(G\,uu'\) and \(G\,vv'\) with scalar states. CH2 is the special case
   of charges \(\tfrac12G\tfrac{\theta'}\theta u^2\). The general case is any pair of functions with
   \(G\,uu'\le h(u)+h'(u')\), which may depend on the state.
3. One test at each radial control over triples \(P\) and \((u,v)\in A(P)\), adding the channel
   charges to the three label terms. A rigorous outer description of \(A(P)\) on mesh boxes is
   needed here.
4. The steps of the stored proofs that do not involve the tables: rounding of the labels,
   truncation of the radial range, interpolation between rates and the equality case.

What has been tested, with [the lift search](check_three_cell_one_mode_lifts.py), option `schur`,
full triangles only:

* with the weights taken from the profile itself the unary form loses almost nothing. At
  \(.97\) the Wu–Peng profile of core radius \(.02\) gives \(-2.83\cdot10^{-6}\) against
  \(-2.84\cdot10^{-6}\) for the one-mode bound, where the centred value is \(+1.9\cdot10^{-6}\);
* with **one fixed pair of weights**, from that profile, 10 of 14 ascents end negative at each of
  \(.9625\) and \(.97\), including all runs that start from Wu–Peng profiles of core radius
  \(.02\) to \(.3\) at norms \(.014\) to \(.1\), where the centred value is positive at \(.97\).
  At \(.975\) only 6 of 14 end negative;
* the four failures at \(.9625\) and \(.97\) are of two kinds. Profiles at a smaller scale than
  the reference (core radius \(.005\), norm \(.003\)) end positive with ratio up to \(+.11\) to
  the squared norm. Profiles in which one label fills the core end positive at norm \(.05\)
  although their centred value is strongly negative.

So one fixed weight is not enough. Charges that depend on the state, item 2, are needed, and
they have to be found together with the label prices.

The stored prices cannot be carried to a new rate. The
[transfer diagnostic](check_three_cell_adaptive_rounding_transfer.py) replays the \(.9325\) prices
and charges of [AR4](THREE_CELL_ADAPTIVE_ROUNDING.md#ar4-extension-through-9325) in the existing
checker. It reproduces the reserve \(.00126\) at \(.9325\). At \(.933\) the largest pair repair
rises from \(.0002\) to \(.19\) and the reserve is \(-.0144\). At \(.934\) it is \(-.0467\).

Open obligations for a slab proved in this way, none of them started:

* a search that produces label prices at a new rate. This now exists for the centred value:
  [the recorded search](search_three_cell_gram_prices.py) produced the \(.933\) certificate of
  [RF2](THREE_CELL_REFINED_WIDTHS.md) on a refined width grid. It has no channel terms;
* the extension of the pair and node tests by the two channels, with directed rounding;
* the outer description of \(A(P)\) and the effect of label rounding on \(s_\ell\) at a node;
* the rate interpolation for the terms with \(G\).

### Reduced channel states

CH3 to CH5 are proved here. They are unreviewed and are not graph claims. They replace the
modulus \(v\) of CH1 by a signed complex state and remove the mirror image of the tripod from the
state space.

For an admissible \(c\) at one radius let \(\alpha,\beta,u,v\) be as in CH1 and put
\[
 U=\max(u,v),\qquad B=\min(u,v)\,e^{i\chi},\quad \chi=\arg\beta-\arg\alpha,\qquad \kappa=|B|^2/U ,
\]
with \(\chi\) arbitrary and \(\kappa=0\) where a modulus vanishes. The state \((U,B)\) does not
change under a rotation of \(c\) or under \(c\mapsto\bar c\). Both orientations of the tripod have
the state \((\sqrt3s_0,0)\).

**CH3 (pair bound).** For admissible \(c,c'\) at two radii,
\[
 \operatorname{Re}\sum_\ell c_\ell\bar c'_\ell\ \le\ |UU'+B\bar B'|\ \le\ UU'+\operatorname{Re}B\bar B'+\tfrac12\kappa\kappa' .
\]
Proof. Write \(\alpha=ue^{i\varphi}\), \(\beta=ve^{i(\varphi+\chi)}\) and \(\theta=\chi-\chi'\). Then
\(\alpha\bar\alpha'+\beta\bar\beta'=e^{i(\varphi-\varphi')}(uu'+vv'e^{i\theta})\), so the left side is at most
\(|uu'+vv'e^{i\theta}|\). The squares of \(|uu'+vv'e^{i\theta}|\) and \(|UU'+B\bar B'|\) have the same
cross term \(2uvu'v'\cos\theta\). Their other terms agree if \(u-v\) and \(u'-v'\) have the same sign
and differ by \((u^2-v^2)(v'^2-u'^2)\ge0\) otherwise. For the second inequality put
\(\rho=|B||B'|/(UU')\le1\) and use \(\sqrt{1+x}\le1+x/2\) with \(x=\rho^2+2\rho\cos\theta\ge-1\).
\(\square\)

All four products have coefficient \(+1\). The first inequality is the best relative rotation of
two triangles, as in the explicit lift of the previous section, now for every admissible pair.

**CH4 (state set).** With \(f_\ell(B)=-\operatorname{Re}(B\omega^\ell)+\sqrt{3s_\ell^2-\operatorname{Im}(B\omega^\ell)^2}\),
\[
 |B|\le U\le\min_\ell f_\ell(B) .
\]
Proof. If \(u\ge v\) then \(3|c_\ell|^2=|\alpha\omega^\ell+\beta\omega^{-\ell}|^2=|U+B\omega^\ell|^2\). If
\(u<v\) the same expression equals \(|U+\bar B\omega^{-\ell}|^2\), which is its conjugate. Solve
\(|U+B\omega^\ell|^2\le3s_\ell^2\) for \(U\ge0\). \(\square\)

**CH5 (cone at the full triangle).** Each \(f_\ell\) is concave. Let \(S=\sum s_\ell^2\),
\(\tau=\sum s_\ell^2\omega^\ell\), \(a^2=\tfrac12(S+\sqrt{S^2-4|\tau|^2})\) and \(B^*=\bar\tau/a\). Then
\(f_\ell(B^*)=a\) for all \(\ell\), and for every state at the same triple
\[
 U\le a+\min_\ell\nabla f_\ell(B^*)\cdot(B-B^*) .
\]
Proof. A full triangle with \(\alpha=a>0\) has \(\alpha\bar\beta=\tau\), so its state is \((a,B^*)\) and
the three constraints are equalities with \(a+\operatorname{Re}(B^*\omega^\ell)\ge0\). Tangent planes
of concave functions lie above them. \(\square\)

At the tripod the three gradients are unit vectors at angles \(2\pi/3\), so
\(U\le a-\tfrac12|B-B^*|\) to first order. A state other than the full triangle loses \(U\) at
first order and can gain in \(B\) only what the charges allow.

The [state diagnostic](check_three_cell_channel_states.py) checks CH3 to CH5 on 300,000 random
admissible pairs, including both orientations and short sides, with no violation beyond
\(10^{-15}\). The constant \(c(P)=\min_{|e|=1}\max_\ell(-\nabla f_\ell(B^*)\cdot e)\) is at least
\(.486\), \(.432\), \(.363\) and \(.219\) in the sample for triples within \(.01\), \(.05\), \(.1\) and
\(.2\) of \(1/3\). It can be negative for larger departures.

**Second order.** For full triangles and \(p=1/3+z\), \(B^*\) is linear in \(z\) to first order with
\(|B^*|^2=\tfrac12|z|^2\) and \(\operatorname{Re}B^*\bar B^{*\prime}=\tfrac12z\cdot z'\). So
\(UU'+\operatorname{Re}B\bar B'\) reproduces the second variation \(q_{1/4}\) exactly and \(\kappa\kappa'\)
is of fourth order. With the modulus of CH1 the second variation gains
\(2\langle f_+,Gf_-\rangle\) on a profile \(z=f\,e\) whose scalar factor changes sign. This was derived
by hand.

**Tests** with [the lift search](check_three_cell_one_mode_lifts.py), seven starts at each of
\(.9625\) and \(.97\), 250 steps:

| Lift | Outcome |
|---|---|
| `pair`, \(\lvert aa'+b\bar b'\rvert\) | All 14 negative, ratio to squared norm from \(-.026\) to \(-.010\). |
| `chmod`, \(aa'+\lvert b\rvert\lvert b'\rvert\) | All 14 negative, within 2% of `pair` except one start. The sign loss above was not found by ascent. |
| `paira`, `pair` with the channel \(U\) made unary by \(UU'\le\tfrac12(U^2+U'^2)\) | **Fails.** Positive from the core-filling start at both rates (\(+.007\), \(+.014\)) and from one other at \(.97\). The dropped term \(D_G(a)\) reaches \(8.5\cdot10^{-5}\), more than the whole margin. |

At the ascent endpoints \(\sum G(|m|-\operatorname{Re}m)\), which \(\tfrac12\kappa\kappa'\) bounds, is at
most 1% of the margin. A label vanishes at some radius in most endpoints, so states far from the
tripod occur in near-maximizers.

**Revised design.** Channels \(U\), \(\operatorname{Re}B\), \(\operatorname{Im}B\) and \(\kappa\), each
with pair tables \(G\,tt'\le h(t)+h'(t')\) on scalar knots. Between knots the left side is bilinear
and linear interpolants of the charges are affine in each variable, so knot pairs suffice. The
label tables take \(-G\) in the first harmonic. The test at a radial control is over triples and
states with \(U\le\min_\ell f_\ell(B)\). By CH5 it reduces to the full triangle wherever the slope of
the charges in \(B\) is below \(c(P)\) times their slope in \(U\). The channel charges are then
functions of the triple and are not affine on a mesh box, so the box argument of the stored
certificates needs enclosures of \(a\) and \(B^*\) on boxes.

Not to be repeated: the channel \(U\) cannot be made unary by the arithmetic mean, and one fixed
weight per channel is not enough.

### What a proof of \(\sup B<0\) requires

No interval is moved by this note. On 16 December 2026 the existing certificate chain was read
for reuse, with this outcome.

* The proved range ends at \(.9335\) with margin \(X_r<-.00005E\)
  ([RF4](THREE_CELL_REFINED_WIDTHS.md)), although the centred-arc
  value itself stays negative to about \(.961\). The last three certificates each advance the
  rate by \(.001\) or \(.0005\). Their price files came from an optimizer that is not in the
  repository, so not even the next step of the centred-arc chain can be replayed forward.
* Subtracting the nonnegative deficit of OM1 from that chain would need a lower bound for
  \(\sum_i[\langle s_i,Gs_i\rangle-\operatorname{Re}\langle c_i,G\bar c_i\rangle]\) in terms of the
  energy \(E\), uniform over admissible \(c\). No such bound is known. The maximization over
  \(c\) is of a positive semidefinite form over a convex set, so it is not a convex problem.
* A certificate needs three regimes: a second-variation statement at the tripod, a compact
  middle region, and large departures. The first is certified at single rates in
  [TS1](THREE_CELL_TRIPOD_SECOND_VARIATION.md#ts1-statement), for the two kernels above and under
  stated floating-point assumptions: \(t=1/4\) at \(.9325,.95,.96,.965\) and \(t=0\) at \(.9325\).
  The middle region is open. Large departures are easy, since both bounds are strongly negative
  there.

What is not known:

* a rigorous upper bound for \(\sup B\);
* whether two to four modes extend the range as the fixed-profile table suggests. For \(M\ge2\)
  the constraint set is not the product of discs used here;
* for \(M\ge2\), the supremum of the right side over admissible low-mode data, which can exceed
  its value at the canonical tiling;
* whether other profiles place the false gain at pairs with large \(a\), where few modes retain
  almost nothing;
* a usable description of the admissible set of \((p_i,c_{i,1},\dots,c_{i,M})_{i\le3}\) for a
  tiling. Necessary conditions are \(\sum_ic_{i,m}=0\), \(|c_{i,m}|\le\sin(\pi p_i)/\pi\) for
  \(m=1\), and positivity of the Toeplitz matrices of each \(1_{E_i}\).

A first numerical search for a positive centred-arc gain used a uniform radial grid of spacing
\(.0375\). It found nothing at \(.90,.95,.98\) because the gain lives in a core of radius about
\(.02\) and has size \(10^{-6}\). A search for such profiles must resolve the core and should first
reproduce the three values printed by Wu and Peng.

## Literature screened on the same day

Statements were read. No proof was audited.

* P. Wu and Q. Peng, *Spectral stability, convex classification, and structural obstructions for
  three equal Gaussian cells*, Zenodo, 9 December 2026, record 24991297, PDF SHA-256
  `40e5ef47eeb6d8463dbb553d4c0d7c5b6afb6a29ea24b67e6f6d8f2c9041d97e`. It states a
  second-variation gap for \(1/3<r<1\) (Theorem 2.1), that a planar maximizer with three convex
  cells is the tripod at every positive correlation (Theorem 3.1), a dilation test in one extra
  dimension (Proposition 3.2), qualitative convergence as \(r\to1\) with no threshold, and
  obstructions to finite-moment certificates, convex variance corrections, pairwise \(L^1\)
  calibrations and scalar Hermite multipliers. It says that an unconditional interval ending at one
  is open there. It gives no method for the open interval here. Proposition 3.2 has not been
  compared with [the dilation entry](THREE_CELL_DILATION_CONICAL_ENTRY.md).
* P. Wu and Q. Peng, repository above, version 1.1.0: computer-assisted optimality for
  \(0<r\le.57020\) and the endpoint obstruction used here.
* Fomalhaut, Zenodo 10.5281/zenodo.24329799, 18 November 2026: announces optimality for
  \(0\le r\le3/4\). Abstract only.
* Powehi, Zenodo 10.5281/zenodo.24384708, 20 November 2026: a necessary stationarity test for
  radial jumps, stating that it gives no new range. Abstract only.

None of these reaches beyond \(3/4\).

## Replay

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_centred_arc_ceiling.py
.venv/bin/python research/plurality-stability/check_three_cell_fragmentation_charge.py
(cd research/plurality-stability && ../../.venv/bin/python check_three_cell_pairwise_tiling_value.py)
~~~

The third script takes about two minutes and asserts the signs and ranges of item 8.

The second script runs in seconds and asserts the linear gain, the quadratic deficit and grid
stability of item 3.

It needs NumPy and SciPy and takes several minutes. It prints the centred and tiled gains and
asserts the signs in the table at \(r=.95,.96,.9625,.98\) for \(R=.02\). Floating point only.
