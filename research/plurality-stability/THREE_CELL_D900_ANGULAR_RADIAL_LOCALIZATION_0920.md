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

## A finite triangle comparison with exact angular discretization

The following upper comparison couples the retained angular
blocks and all radial probes through one same-label kernel.
It applies to any balanced ordinary planar partition. To use it
on a right contact at rate \(r\), choose an integer \(K\ge2\) and
write
\[
  \mathcal C_K(r)=K(S_r(T)-1/3)-r S'_r(T).
\]
Value contact and the slope inequality require
\[
   \mathcal C_K(r)
       \le \sum_{m=1}^{K-1}(K-m)r^m W_m(A).                     \tag{AL3}
\]
Indeed the full signed energy also has the terms with \(m\ge K\),
all of which are nonpositive. This is the same signed slope
test as above, but any useful finite cutoff may be used.

### Independent jitter and common angular rotation

Choose nonnegative measurable radial weights \(w_a(t)\) with
\(\sum_a w_a=1\), and set
\(\lambda_a=\int w_a\,d\nu>0\). A radial state \(a\) has law
\(w_a\,d\nu/\lambda_a\). Take an angular grid of size \(J>2(K-1)\).
A point in angular state \(k\) has angle
\(\Theta+2\pi k/J+\xi\), where \(\Theta\) is a uniform common
rotation and \(\xi\) is uniform on \([-\pi/J,\pi/J]\).
Draw the radial variables and the jitters independently for
each endpoint conditional on the common rotation, including
when their state indices agree. Let \(F_{ab,k}\) be the
expected same-label indicator for states \((a,0),(b,k)\).
Then
\[
 \begin{split}
 &0\le F_{ab,k}\le1,\qquad
    F_{ab,k}=F_{ba,-k},\qquad F_{aa,0}\ge1/3,\\
 &F_{ab,k}+F_{bc,\ell-k}-F_{ac,\ell}\le1,\qquad
 \sum_b\frac{\lambda_b}{J}\sum_k F_{ab,k}=1/3 .                  \tag{AL4}
 \end{split}
\]
The lower on \(F_{aa,0}\) follows from the sum of three
squared conditional probabilities. Each triangle follows by
drawing three points with the stated joint law and applying
transitivity before taking expectation. The balance row
averages the second endpoint over all radial and angular states,
so this endpoint is Gaussian even conditional on \(\Theta\).

For every true angular frequency \(m\), let \(Z_m\) have rows
\[
  (Z_m)_{ai}=\frac1{\lambda_a}\int w_a(t)a_{i,m}(t)\,d\nu(t).
\]
Put \(\widehat F_\ell=J^{-1}\sum_k e^{2\pi\mathrm i\ell k/J}F_{\cdot\cdot,k}\).
With the convention \(a_{i,m}(t)=\int e^{-\mathrm im\theta}
1_{A_i(t)}(\theta)\,d\sigma(\theta)\), common rotation gives
\[
       \widehat F_\ell
           = \sum_{m\equiv\ell\ (J)}
                \operatorname{sinc}^2(\pi m/J)\, Z_m Z_m^* ,
          \qquad \operatorname{sinc}(x)=\sin(x)/x .             \tag{AL5}
\]
The sum converges absolutely entrywise by Cauchy--Schwarz
and angular Parseval. The two jitters give the two sinc factors.
Every alias in a nonzero frequency is positive semidefinite,
whereas all the nonzero aliases of frequency zero vanish:
\(\widehat F_0=Z_0 Z_0^*\). In particular all radial Gram
constraints built using the same weights \(w_a\) can be imposed
exactly at frequency zero. Upper comparison of a retained
nonzero block uses the reciprocal sinc-square factor, without
an additive angular projection error.

### Consistency of overlapping radial states

The Bernstein states need not have disjoint support. They
are sampled from the same labelled plane, so their overlaps
supply additional affine inequalities. For real vectors
\(g,h\) of sum zero, put
\[
 V(g)=\tfrac12\int\left|\sum_a
                     g_a w_a(t)/\lambda_a\right|\,d\nu(t).
\]
Writing \(F_k=F_{\cdot\cdot,k}\) gives
\[
       |g^{\mathsf T}F_k e_b|\le V(g),\qquad
       |g^{\mathsf T}F_k h|\le2V(g)V(h).                        \tag{AL6}
\]
To see this condition first on the common angular rotation.
A signed radial mixture with coefficients \(g\) and its
bin jitter produces a label vector in \(V(g)(\Delta_3-\Delta_3)\),
by the positive and negative parts of the signed density.
A single state produces a vector in \(\Delta_3\). The first
dot product is bounded in absolute value by \(V(g)\);
two signed label vectors have norms at most \(\sqrt2 V(g)\)
and \(\sqrt2 V(h)\). Averaging preserves both inequalities.
In particular, neighboring states can use \(g=e_a-e_{a'}\).
Any such fixed vectors give affine LP guards, with right
sides computed from the state densities. For piecewise
Bernstein densities, a directed partition at the roots of
the corresponding polynomials gives their exact weighted
total variations, with interval root enclosures if needed.

### Radial transfer and a finite signed linear program

For total Hermite degree \(m=\ell+2j\) use the normalized
radial function
\[
 u_{\ell,j}(t)=
    \sqrt{j!/(\ell+j)!}\,t^{\ell/2} L_j^{(\ell)}(t).
\]
If \(\widetilde u=\sum_a c_a w_a\) approximates this function
with ordinary radial \(L^2\) error at most \(\varepsilon\), put
\(v_a=\lambda_a c_a\). For \(\ell>0\) the computed positive
linear row
\[
       \frac{2v^{\mathsf T}\operatorname{Re}\widehat F_\ell v}
            {\operatorname{sinc}^2(\pi\ell/J)}
\]
majorizes the degree-\((m,\ell)\) energy computed with
\(\widetilde u\). Indeed the latter energy is
\(2\|v^{\mathsf T}Z_\ell\|^2\), and (AL5) supplies the matrix
inequality for every real \(v\). At frequency zero use
\(v^{\mathsf T}(\widehat F_0-\mathbf1\mathbf1^{\mathsf T}/3)v\).
This is the exact radial squared norm for \(\widetilde u\)
on the centered label profile, without assuming that
\(\widetilde u\) has zero radial mean.

The original degree-\((m,\ell)\) energy is bounded above by
the corresponding row plus \((2/3)(2+\varepsilon)\varepsilon\).
For this, the error in the label moment vector is bounded
by \(\sqrt{2/3}\,\varepsilon\), counting the factor \(\sqrt2\)
for nonzero angular frequency. Cauchy--Schwarz gives this
from the ordinary radial norm of the centered width vector
or \(\int2\sum_i|a_{i,\ell}|^2\,d\nu\), both at most \(2/3\)
by balance and Parseval. The exact moment vector has norm at
most \(\sqrt{2/3}\), since \(u_{\ell,j}\) has unit radial norm.
The same reasoning permits imposing intervals on radial
probe Gram entries. In particular if a diagonal \(G\) for
an exact radial probe is in \([l,u]\), and its radial
approximation has error at most \(\varepsilon\), its
computed diagonal is in
\[
 [\,(\sqrt l-\sqrt{2/3}\varepsilon)_+^2,\,
                 (\sqrt u+\sqrt{2/3}\varepsilon)^2\,].
\]
Off-diagonal entries follow by polarization, using the same
weights for the two probes.

There is also a shared error for the whole signed head.
Write \(b_{\ell j}=(K-\ell-2j)r^{\ell+2j}\) for its
positive weights, and \(e_{\ell j}=u_{\ell,j}-\widetilde u_{\ell,j}\).
Then one may charge a single error in the square-root energy:
\[
 \left(\sum_{1\le m<K}(K-m)r^m W_m(A)\right)^{1/2}
 \ \le\
     \sqrt{\widetilde Q_{\mathrm{LP}}}
    +\sqrt{2/3}\int
          \max_\ell\left(\sum_j b_{\ell j}|e_{\ell j}(t)|^2
                  \right)^{1/2}d\nu(t).                       \tag{AL7}
\]
Here the head excludes the constant degree and
\(\widetilde Q_{\mathrm{LP}}\) is its sum of finite linear
upper rows. For the shared error use the label
vectors \(a_0(t)-\mathbf1/3\) and \(\sqrt2\,a_\ell(t)\) for
\(\ell>0\). Their **combined** pointwise squared norm is
\[
  \sum_i (p_i(t)-1/3)^2+
         \sum_{\ell>0}2\sum_i |a_{i,\ell}(t)|^2=\tfrac23.
\]
Therefore the displayed \(\sqrt{2/3}\) already applies to the
entire head, including frequency zero with the prescribed
centering. Apply the integral triangle inequality in the
finite Hilbert space of Hermite moment blocks. The relaxed
linear rows majorize the computed squares simultaneously.

A choice of states requiring no step-function projection of
the radial head is available. Cut at finite \(t=T\), put
\(x=\sqrt t\), and use nonnegative Bernstein polynomial
weights on subintervals of \([0,\sqrt T]\), with an extra
tail state. Their sum is one and their span contains every
polynomial of degree at most the Bernstein order on each
subinterval. All \(u_{\ell,j}\) in (AL3) are polynomials in
\(x\), of degree at most \(K-1\). Their coefficients can
therefore be matched exactly below \(T\). The radial
error then comes only from the omitted head moments on
\(t>T\), bounded by Gaussian tail integrals of polynomial
squares. The same construction represents finite Laguerre
probes with sufficiently high order, or one can pay a
directed \(L^2\) error in their approximation. The tail
state preserves the balance identity in either case.

Thus (AL4), any directed radial Gram intervals, and the
linear upper on (AL3) give a checkable finite criterion for
an entire region of radial moments. One may use a subset
of triangles proposed by an LP solver, provided the final
upper is certified with all error debits. This derivation
does not show that the resulting upper is below
\(\mathcal C_K(r)\) on the full low ray. In particular,
a positive margin on a raster with projected head
coefficients cannot be used without the transfer above.

### Transfer-aware numerical test at .920

The finite comparison has a numerical implementation at
\(r=.920,\ K=8\), on 16 angular bins and 21 positive radial
states. The states use degree-four Bernstein weights on
the square-root radial intervals with endpoints
\(0,1,2,3.15,4.9\), plus the tail state. The first-probe
physical rectangle is enclosed by a larger set specified
by its squared radial Gram diagonal and a loose
cross-probe guard. The interpolated states give a
square-root head transfer cost about \(.0027088\) in
floating point, using a conservative constant one in
the residual integral of (AL7).

With total variation guards and triangle separation,
five LP solves gave a transferred upper about \(3.06136\)
against \(\mathcal C_8(.920)\doteq2.77116\).
Some unadded triangles remain violated. This pilot
establishes neither a right-contact exclusion nor an adverse
feasible kernel for the complete relaxation.
Its radial interpolation error was about \(.00947\)
at the upper in squared energy, so shrinking that error
alone would not close the displayed numerical bound.
The optional Gram run adds directional positive-semidefinite
and shared covariance guards on the same variables.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/experiment_three_cell_d900_joint_triangle_0920.py
~~~

[Reproducible floating-point pilot](experiment_three_cell_d900_joint_triangle_0920.py).

A grouped calculation subsequently gave an exact obstruction
to this finite triangle and total-variation model. It satisfies
all triangles after exact balance correction and exceeds the
signed-head threshold by more than \(.18735\). It violates
a four-state three-label inequality and the angular Gram guard.
[Directed grouped obstruction](THREE_CELL_D900_TRIANGLE_OBSTRUCTION_0920.md).
