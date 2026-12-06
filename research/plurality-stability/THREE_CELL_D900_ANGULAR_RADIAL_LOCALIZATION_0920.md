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

## A common three-label frame and an angular alias budget

Positive semidefinite Fourier blocks retain pairwise compatibility.
A centered three-label assignment has only two label directions.
This adds a rank constraint at frequency zero and a joint trace
constraint at the nonzero frequencies. Neither condition needs
the value-contact or slope hypotheses.

### Recover the radial Gram from two labelled probes

Let \(p_a\) be the vector of the three conditional masses on
radial state \(a\), and set \(z_a=p_a-\mathbf1/3\).
Put \(C=\widehat F_0-\mathbf1\mathbf1^{\mathsf T}/3\), so
\(C_{ab}=z_a\cdot z_b\) by (AL5). Let \(B\) have two columns
\((\lambda_a c^{(j)}_a)_a\) representing any two approximated
radial probes, and let \(U\) have columns
\(u_j=\sum_a B_{aj}z_a\). The projected probe Gram is
\(G=B^{\mathsf T}CB=U^{\mathsf T}U\). If \(G\succ0\), put
\(b_a=(CB)_{a,\cdot}^{\mathsf T}\). Then the exact identities are
\[
  C=CB\,G^{-1}B^{\mathsf T}C,\qquad
  p_a=\mathbf1/3+UG^{-1}b_a.                                 \tag{AL8}
\]
Indeed \(u_1,u_2\) span the centered label plane, so the
first identity is equality in the Gram projection onto
those two columns. The second follows from
\(b_a=U^{\mathsf T}z_a\).

For prescribed actual projected head coordinates \(U\),
(AL8) also characterizes the compatibility of the
**state-level** width table. If \(G=U^{\mathsf T}U\succ0\)
and \(C\lambda=0\), an exact factorization by these labelled
state masses exists precisely when the first identity holds
and each \(b_a\) belongs to the same triangle with vertices
\(U^{\mathsf T}\mathbf e_i\), \(1\le i\le3\).
The three masses in the displayed formula sum to one.
They are nonnegative by the triangle constraint, their mean
under \(\lambda\) is balanced, and their centered Gram
and two probes are exactly \(C,U\). In the absence of
a prescribed label frame, one common placement of the
two probe vectors must work for all states.

For overlapping radial states, also require the recovered
\(p_a\) to be the averages of a shared measurable width law.
The exact support in any collection of three-label prices
\(\omega_a\) is
\[
 \sum_a\omega_a\cdot p_a\le
 \int \max_{1\le i\le3}\ \sum_a
                  \omega_{ai} w_a(t)/\lambda_a\,d\nu(t).      \tag{AL9}
\]
All these inequalities together characterize the image of
pointwise simplex-valued widths. This follows by separation
of the compact convex moment image; its support value is
attained by selecting a measurable maximizing label at each
radius. Imposing the balanced mean on the state table gives
exact ordinary balance because the state weights sum to
one. The support at a specified price does not, by itself,
supply a joint angular realization.

For example, one can retain the diagonal constraints
\(C_{aa}=b_a^{\mathsf T}G^{-1}b_a\) when subdividing a
moment region. For a fixed \(G_-\succ0\) with \(G_-\preceq G\),
an affine upper secant of \(b_a^{\mathsf T}G_-^{-1}b_a\)
on the current two-dimensional row box supplies a valid
LP cut. A nonzero diagonal Schur residual rejects a
candidate regardless of its positive-semidefinite test.
A singular probe Gram does not weaken the rank restriction:
all three-by-three principal minors of \(C\) still vanish,
or one can switch to a nonsingular pair of probe columns
if the radial width Gram has rank two.


### Charge higher angular rank to the shared alias mass

Let \(\Lambda=\operatorname{diag}(\lambda_a)\), and let
\(L\subset\{1,\ldots,\lfloor(J-1)/2\rfloor\}\).
For \(\ell\in L\) define
\[
 \begin{split}
   B_\ell &=
     \Lambda^{1/2}\widehat F_\ell\Lambda^{1/2}
                       /\operatorname{sinc}^2(\pi\ell/J),\\
   A_\ell &=\Lambda^{1/2}Z_\ell Z_\ell^*\Lambda^{1/2},
   \qquad
   \beta_\ell=\left(\frac{\ell}{J-\ell}\right)^2 .
 \end{split}
\]
Here \(A_\ell\) has rank at most two because the three
nonconstant Fourier coefficients sum to zero. Using (AL5)
gives \(E_\ell=B_\ell-A_\ell\succeq0\), and
\[
   \operatorname{tr}E_\ell
    \le \beta_\ell\!\!
       \sum_{\substack{m\equiv\ell\ (J)\\m\ne\ell}}
            \operatorname{tr}(\Lambda Z_mZ_m^*).
\]
Indeed every ratio of squared sinc factors is
\(\ell^2/m^2\), with \(|m|\ge J-\ell\) in the sum.
Let \(\tau_2(B)\) be the sum of all but the two largest
eigenvalues of a positive semidefinite matrix \(B\).
Then \(\operatorname{tr}E_\ell\ge\tau_2(B_\ell)\).
To see this compress \(E_\ell\) to the orthogonal
complement of the range of \(A_\ell\) and use the
variational characterization of the sum of the smallest
eigenvalues of \(B_\ell\).

Circular Parseval, followed by Jensen on each radial state,
gives \(\sum_m\operatorname{tr}(\Lambda Z_mZ_m^*)\le1\).
The residue classes \(\pm\ell\), \(\ell\in L\), are disjoint,
and conjugate classes have the same energy. Their combined
true energy is therefore bounded below by the sum of the
observed energies plus their alias debits. Explicitly,
\[
   \operatorname{tr}(\Lambda\widehat F_0)
     +2\sum_{\ell\in L}
       \left[\operatorname{tr} B_\ell+
            (\beta_\ell^{-1}-1)\tau_2(B_\ell)\right]\le1.       \tag{AL10}
\]
This shares the same ordinary-assignment Parseval budget
across the different Fourier blocks. If a matrix uses a
third angular color direction in a small residue class, that
direction must come from the distant aliases and costs at
least the corresponding factor \(\beta_\ell^{-1}-1\).
The debit can also distinguish the successive aliases.
Order the integers \(m_j\equiv\ell\pmod J\) by increasing
\(|m_j|\), starting with \(m_1=\ell\), and set
\(c_j=(\ell/m_j)^2\).
Every partial sum of the first \(k\) positive matrices
in \(B_\ell\) has rank at most \(2k\).
Writing \(T_k(B_\ell)=\sum_{i>2k}\lambda_i(B_\ell)\) for
the ordered spectral tail, the remaining matrices must
have trace at least \(T_k(B_\ell)\).
If \(n\) is the state count, this gives the stronger debit
\[
  \operatorname{tr} B_\ell+
    \sum_{k=1}^{\lfloor(n-1)/2\rfloor}
           (c_{k+1}^{-1}-c_k^{-1})T_k(B_\ell)                 \tag{AL11}
\]
in place of each bracket of (AL10).
To verify it, let \(d_j\) be the trace of the \(j\)-th
matrix in the alias sum, including its factor \(c_j\).
The unattenuated mass is \(\sum_j d_j/c_j\). Write
\(c_j^{-1}=1+\sum_{k<j}(c_{k+1}^{-1}-c_k^{-1})\) and use
\(\sum_{j>k}d_j\ge T_k(B_\ell)\). All coefficients have
the lower-bound sign. The expression is sharp for a
generic positive semidefinite decomposition into rank-two
terms: assign the largest two eigenvalues to the first
alias, the next two to the second, and so on. Actual
conditional labels impose further constraints.

The spectral lower bounds can also be taken on any fixed
orthonormal compression in the weighted radial state space.
Eigenvalue interlacing gives lower bounds on the spectral
tails of the full block. In particular a three-dimensional
compression with minimum eigenvalue \(b>0\) certifies
\(T_1(B_\ell)\ge b\). This allows directed tests within
the span of selected physical probes. The global low-ray
comparison remains to be established.

### Check the common placement in the label simplex

Even a rank-two, exactly balanced radial Gram may fail to
give nonnegative label masses. This can be checked without
introducing a new field of label variables. Factor the
centered radial Gram into planar row vectors \(z_a\) and
write \(r_a=|z_a|\). The centered label triangle has inradius
\(h=1/\sqrt6\) and circumradius \(2h\).
If \(r_a\le h\), state \(a\) puts no restriction on the
rotation. If \(r_a>2h\), no placement is possible.
For \(h<r_a\le2h\), its permissible angular deviation
from the nearest vertex direction is at most
\[
           \vartheta_a=\frac\pi3-\arccos(h/r_a).
\]
Indeed the closest side normal makes angle
\(\pi/3-|\vartheta|\) with a vector at deviation
\(\vartheta\) from a vertex direction. Its projection
must be at most \(h\).

Write \(\phi_a\) for the angle of \(z_a\) in the chosen
factorization. A common rotation exists exactly when the
arcs centered at \(-\phi_a\) with radii \(\vartheta_a\)
intersect on the circle of length \(2\pi/3\), omitting
the states with \(r_a\le h\). Reflection just reflects
the entire chosen frame and preserves this existence test.
Consequently any two states with \(r_a,r_b>h\) must satisfy
\[
 \operatorname{dist}\left(
   \arccos\!\left(\frac{C_{ab}}{\sqrt{C_{aa}C_{bb}}}\right),
                          \frac{2\pi}{3}\mathbb Z\right)
                    \ \le\ \vartheta_a+\vartheta_b .           \tag{AL12}
\]
This test uses only three Gram entries and is reversible for
a two-state table. For larger tables use the intersection
with all states in one rotation. A prescribed physical
head can further restrict that rotation, and the recovered
masses must still satisfy the shared radial support (AL9)
before testing their angular realizability.

## Signed overlap and label closure in the angular blocks

Fix the radial weights and angular jitter of (AL4).
For arbitrary real coefficients \(v_a\), define the signed
radial density
\[
        h_v(t)=\sum_a v_a w_a(t)/\lambda_a .
\]
Then every nonzero residue \(\ell\) satisfies
\[
       v^{\mathsf T}\widehat F_\ell v
           \ \le\ \frac{9}{4\pi^2}
                      \left(\int|h_v|\,d\nu\right)^2 .        \tag{AL13}
\]
This is a linear constraint on the finite kernel for each
fixed direction \(v\), and retains overlap cancellations
between the radial states even if none of their pairwise
total-variation constraints detects the violation.

To prove it, each actual circle of width vector \(p(t)\)
obeys
\(\sum_i|a_{i,m}(t)|^2\le\pi^{-2}\sum_i\sin^2(\pi p_i(t))
\le9/(4\pi^2)\) for \(m\ne0\).
The first inequality is the circle cap for the projection
onto the harmonic in its own phase. For the second,
if \(A+B+C=\pi\), the identity
\(\sum\sin^2 A=2+2\cos A\cos B\cos C\) gives the bound
when one cosine is nonpositive. Otherwise concavity of
\(\log\cos\) gives product at most \(1/8\).
Minkowski in labelled coefficient space bounds
\(\|\int h_v a_m\,d\nu\|\) by
\((3/(2\pi))\int |h_v|\,d\nu\).
Use (AL5) and
\(\sum_{m\equiv\ell\ (J)}\operatorname{sinc}^2(\pi m/J)=1\).
The latter is Parseval for the function equal to
\(\exp(2\pi i\ell k/J)\) on the \(k\)-th angular bin.
For specified pointwise widths the right side can also use
\(\sum_i(\int |h_v|\sin(\pi p_i(t))/\pi\,d\nu)^2\).
The universal bound in (AL13) needs no such specification.

One useful direction uses the signed Bernstein combination
\((1,-4,6,-4,1)\) on a degree-four radial panel, multiplied
entrywise by its state masses. Its signed density is the
degree-four Legendre polynomial in the normalized panel
coordinate on \([-1,1]\), zero elsewhere. The exact
\(L^1\) mass integrates between the roots of that polynomial.
This uses a direction across an entire panel rather than
pairwise variations.

For the next constraint, retain the actual conditional
radial masses \(p_a\) and put
\(V_a=(1-\|p_a\|^2)/2\).
Let \(G_\ell=\widehat F_\ell/\operatorname{sinc}^2(\pi\ell/J)\)
in the unweighted state coordinates.
For \(1\le\ell<J/2\), write \(G_\ell=Z_\ell Z_\ell^*+E_\ell\)
as in (AL5), and put \(\beta_\ell=(\ell/(J-\ell))^2\).
Then
\[
 |(G_\ell)_{ab}|
   \le \mathfrak F(p_a,p_b)
         +\frac{\beta_\ell}{1-\beta_\ell}
              \sqrt{(V_a-(G_\ell)_{aa})(V_b-(G_\ell)_{bb})}.
                                                               \tag{AL14}
\]
Here \(\mathfrak F\) is the
[exact closing-triple pairing envelope (AM2)](THREE_CELL_EXACT_ANGULAR_MOMENT_ENVELOPE.md#the-exact-angular-maximum-and-its-two-dimensional-dual).

For the proof the conditional angular label vector on
state \(a\) is simplex-valued, with mean \(p_a\) and
coefficients given by the \(a\)-th rows of the \(Z_m\).
The bound \(\int\sum_i f_{a,i}(\theta)^2\,d\sigma(\theta)\le1\)
gives by Parseval the total positive-frequency budget \(V_a\).
The residue class \(\ell\) takes at most one member of
each pair of conjugate frequencies. Consequently
\[
   (E_\ell)_{aa}\le
       \beta_\ell(V_a-\|Z_{\ell,a}\|^2)
       \quad\Longrightarrow\quad
   (E_\ell)_{aa}\le
       \frac{\beta_\ell}{1-\beta_\ell}(V_a-(G_\ell)_{aa}).
\]
Cauchy--Schwarz in the positive alias remainder gives the
second term of (AL14). The main frequency vectors have
the sine caps at the conditional masses and close across
labels. The upper direction of (AM2) therefore applies,
including to fractional conditional angular slices and
nonzero harmonics other than the first.

At a fixed radial width table (AL14) has a second-order
cone representation. It also gives affine rows for any
fixed positive \(\tau\) by majorizing the square root
by \([\tau(V_a-(G_\ell)_{aa})+
       (V_b-(G_\ell)_{bb})/\tau]/2\), and testing a real
direction of the off-diagonal entry. For the pairing cap
one may take any positive \(2\times2\) matrix \(X\) in
(AM1)–(AM2). Optimizing its scalar scale gives the valid
upper \(\sqrt{s_{p_a}(X)s_{p_b}(X^{-1})}\), where the
supports use the corresponding sine caps. Thus these
rows can be checked with one fixed rational matrix on
any specified width table.


## A radial covariance budget shared by the labelled angular blocks

Write \(v_a=w_a/\lambda_a\) for the radial state densities of (AL4).
For each frequency retain the labelled vector
\(z_m=(\int v_a(t)a_{i,m}(t)\,d\nu(t))_{a,i}\).
Before tracing over labels, the jittered joint probability kernel
has Fourier block
\[
  Y_\ell=\sum_{m\equiv\ell\ (J)}
                  \operatorname{sinc}^2(\pi m/J) z_m z_m^* .
\]
Indeed each shifted circle-bin label probability vector is a linear
average of the same assignment. The common rotation eliminates
unequal frequencies. In particular every joint probability in
physical angle bins is nonnegative, the two marginals are the
conditional state masses, and \(Y_0=z_0z_0^{\mathsf T}\).
The same-label kernel of (AL5) traces each state-by-state block
over labels. A full labelled block before reflection averaging
has one exterior product per true frequency, so the associated
alias debit (AL11) uses spectral tails beyond rank \(k\) in place
of those beyond rank \(2k\). After retaining just the real part
each true frequency contributes rank at most two.

Set \(\Gamma(p)=\operatorname{diag}(p)-pp^{\mathsf T}\) and put
\[
 {\cal K}=\sum_{\ell=1}^{\lfloor J/2\rfloor}
         b_\ell\operatorname{Re}Y_\ell/\operatorname{sinc}^2(\pi\ell/J),
 \qquad
 b_\ell=\begin{cases}
 1,&2\ell=J,\\
 2,&2\ell<J .
 \end{cases}
\]
For every nonnegative probability density \(g\) relative to \(\nu\),
and every real test direction \(u=(u_{ai})\), define
\(h_i(t)=\sum_a u_{ai}v_a(t)\).
If \(h\) vanishes outside the support of \(g\), then
\[
        u^{\mathsf T}{\cal K}u
          \le\int \frac{h(t)^{\mathsf T}\Gamma(p(t))h(t)}
                            {g(t)}\,d\nu(t).                    \tag{AL15}
\]
The right side is interpreted as \(+\infty\) if the quotient is
nonintegrable. For each nonzero residue the smallest absolute
frequency has the largest sinc-square factor. The Nyquist class,
when present, is counted once. Hence \({\cal K}\preceq
\sum_{m\ne0}z_m z_m^*\) as real quadratic forms. Circular
Parseval identifies the latter form with the squared angular
\(L^2\) norm of
\(\int h(t)\cdot(1_{A(t)}(\theta)-p(t))\,d\nu(t)\).
Apply Cauchy--Schwarz in radius with the probability \(g\,d\nu\).
At each \(t\), angular integration of the square is exactly
\(h^{\mathsf T}\Gamma(p)h\) by disjointness and completeness of
the labels. This proves (AL15).

For a fixed density \(g\) and fixed widths, (AL15) supplies one matrix
budget, shared over all the frequency blocks. It also supplies
a matrix budget on every subspace of test directions vanishing
off the support of \(g\). In particular for probes supported
on a radial panel \(P\), choose \(g=1_P/\nu(P)\). For arbitrary
profiles the bound \(\Gamma(p)\preceq I_3/2\) is universal, by
the variance bound \(\operatorname{Var}_p h\le
(\max_i h_i-\min_i h_i)^2/4\le |h|^2/2\).
A profile-dependent affine upper can instead use
\[
 \Gamma(p)\preceq
     \operatorname{diag}(p)-pq^{\mathsf T}-qp^{\mathsf T}+qq^{\mathsf T}
\]
for any fixed vector function \(q(t)\). This follows by the
positive semidefiniteness of \((p-q)(p-q)^{\mathsf T}\).
Its entries are controlled by joint linear moments of the
same width function, with signed coefficients. Finally,
minimizing over \(g\) for an individual test direction gives
\[
 u^{\mathsf T}{\cal K}u
    \le \left(\int\sqrt{h^{\mathsf T}\Gamma(p)h}\,d\nu\right)^2 .
\]
Use \(g\) proportional to the displayed square root, or
approximate this choice by positive densities if the square
root vanishes on a set where \(h\ne0\).

For the same-label trace, a real signed radial density
\(h=\sum_a d_av_a\) supported on \(P\) gives the consequence
\[
 \sum_{\ell=1}^{\lfloor J/2\rfloor}
       \frac{b_\ell\,d^{\mathsf T}\widehat F_\ell d}
                         {\operatorname{sinc}^2(\pi\ell/J)}
 \le \nu(P)\int_P h^2(1-|p|^2)\,d\nu
 \le \tfrac23\nu(P)\int_P h^2\,d\nu.                           \tag{AL16}
\]
To see this sum (AL15) over the three individual label
directions \(u=d\otimes\mathbf e_i\).
The directed anchored-width replay obtains a left side
greater than \(0.08306\) and a universal right side less
than \(0.02632\). It uses the first-panel degree-four
Legendre density in (AL13), now testing all residues together.
This rejects the same adverse finite kernel for every proposed
label lift, including lifts with arbitrary widths.

In a floating-point pilot on the fixed 13-knot width function,
a scan of the same-label triangles and four-state constraints
together with the joint labelled block and local covariance
budgets gave a grouped head of about \(2.77276\), before
radial interpolation, versus \(2.77116\) required at .920.
The largest residual found by the same-label separator was about
\(1.2\cdot10^{-7}\), and the solve was entirely numerical.
The \(14\)-state grouping changes the radial approximation.
Numerical evaluation of (AL7) with the actual grouped head
coefficients gives a square-root debit about \(0.01636\)
and a corrected comparison about \(2.82750\). Applying the
smaller \(21\)-state ungrouped debit to these coefficients is
invalid. Thus neither the pilot nor the directed rejection of
one finite kernel certifies the anchored width law, much less
the whole low-ray region. Joint transfer of the exact radial
probes in (AL15) would avoid this separate grouped-head debit.

[Directed anchored-width replay](check_three_cell_d900_anchored_width_obstruction_0920.py)


### Exact radial probes in the block comparison

The covariance inequality also applies to signed or unbounded radial
test functions with finite indicated squared integrals. One can
append the exact \(u_{\ell,j}\) from (AL3) to the radial state
functions, while imposing angle-bin probability constraints only on
the nonnegative state subfamily. In the appended family let
\(b_m=(\int v_a a_{i,m})_{a,i}\), with \(v_a\) now ranging over the
state functions and all appended probes. Its extended blocks are
the same alias sum \(b_mb_m^*\) with the same sinc factors.
The original blocks are exact compressions. At \(m=0\) the
extended block is the outer product of the measured radial
coefficients. In a nonzero residue, the trace on the label entries
of the appended \(u_{\ell,j}\) dominates the squared norm of its
degree-\((\ell+2j,\ell)\) Fourier moment after dividing by the sinc
square. Therefore the signed head in (AL3) is bounded by these exact
linear trace rows. No separate grouped-state interpolation error
appears. This uses the covariance of the extended probes, including
their cross terms with the original states, and puts no
nonnegativity constraint on bin entries for signed probes.

### Real angular heads spend the same remaining covariance

Let \(S\) be any fixed matrix upper in (AL15), so
\(\sum_{m\ne0}\operatorname{Re}(z_mz_m^*)\preceq S\).
For \(1\le\ell<J/2\) put \(B_\ell=\operatorname{Re}Y_\ell/
\operatorname{sinc}^2(\pi\ell/J)\), and let \(U_\ell\) have columns
\(\operatorname{Re}z_\ell,\operatorname{Im}z_\ell\).
Use the same label frame and physical orientation for all of
these columns. With
\(E_\ell=B_\ell-U_\ell U_\ell^{\mathsf T}\) and
\(\beta_\ell=(\ell/(J-\ell))^2\), the joint restriction is
\[
  E_\ell\succeq 0,\qquad
  2\sum_{1\le\ell<J/2}(\beta_\ell^{-1}-1)E_\ell
                    \preceq S-{\cal K}.                       \tag{AL18}
\]
In each residue, the normalized alias coefficient is
\(c_m=\ell^2/m^2\le\beta_\ell\) off the main frequency.
Subtracting the de-aliased observed coefficient from the full
coefficient costs \(1-c_m\ge(\beta_\ell^{-1}-1)c_m\). The
positive and negative residues are disjoint and give identical
real forms. The Nyquist and unused residues contribute
nonnegative terms after subtraction, which proves (AL18).

In particular \(B_\ell-\frac{\beta_\ell}{2(1-\beta_\ell)}
(S-{\cal K})\) has at most two positive eigenvalues. In an
oriented numerical fit one may keep the actual linear observations
of the columns of \(U_\ell\), including the centroid at \(\ell=1\),
and use (AL18) on the same lifted head. Replacing the rank-two
terms by unrelated positive matrices would lose the comparison.
In the fixed-width pilot just above, the third largest eigenvalue
of this matrix at \(\ell=3\) was about \(0.00183\) after scaling
each state by \(\sqrt{\lambda_a}\). Thus the remaining numerical
matrix violates a definite ordinary-partition condition even after
the full radial covariance bound. This is a numerical diagnostic
on that pilot matrix. The following complete width-region certificate
uses a separate absolute comparison and does not rely on that matrix.

## A complete radial moment neighborhood of the low-ray anchor

Let \(q\) be the rational 13-knot width function recorded above,
without prescribing its twist, and let \(p\) be the widths of
any ordinary balanced planar partition \(A\). Use one common
permutation of the labels in \(p\) and its measured probes.
Put \(z=p-\mathbf1/3\), \(z_q=q-\mathbf1/3\), and define
\[
 R=\int |z|^2\,d\nu,\qquad
 C=\int z\cdot z_q\,d\nu,\qquad
 R_q=\int |z_q|^2\,d\nu
     =\frac{97122420352086273349}{747093134985236840448}.
\]
The following is a directed whole-region comparison:
\[
  R-2C+R_q\le\frac1{40000}
   \quad\Longrightarrow\quad
  S_r(T)-S_r(A)>10^{-3}
  \qquad(.892\le r\le .925).                                   \tag{AL17}
\]
The inputs are a radial trace and a mixed radial coefficient from
the same ordinary assignment. In particular this covers the rectangle
\(R\le R_q+1/120000,\ C\ge R_q-1/120000\).
The mixed coefficient \(C\) is linear in the three-label moments
against the thirteen piecewise-linear survival hat functions.
The exact trapezoidal balance and the integral of a squared affine
function on each survival panel give \(R_q\).
The directed physical probe location of \(q\) is in the interior
of the low-positive-ray box. Intersecting (AL17) with that box gives a
nonempty continuous moment region containing the anchor.
The result makes no assumptions on frequency allocation, angular
arrangement, stationarity or the right-contact derivative.

For the proof, write \(g_p\) for the three independently aligned arc
indicators at widths \(p\), using a fixed center for each label on
all radii. Write \(g_q\) similarly. Their total squared norms are
one, and each component of each assignment has Gaussian mean \(1/3\).
Circular rearrangement of the Mehler angular kernel gives
\(S_r(A)\le \sum_i\langle g_{p,i},T_rg_{p,i}\rangle\).
The signed difference of the two arc energies equals
\[
 \sum_i\langle g_{p,i}-g_{q,i},\,T_r(g_{p,i}+g_{q,i})-1\rangle .
\]
The constant is permissible by exact balance, and the second factor
has absolute value at most one. Because the arcs of one label share
their center, their symmetric difference at each radius has measure
\(|p_i-q_i|\). Thus the absolute energy difference is at most
\(\int\sum_i|p_i-q_i|\,d\nu\le \sqrt{3}/200\) under (AL17).

For the fixed width law \(q\), apply the positive polar Mehler expansion.
In degree \(n\), the radial probability is Gamma with shape \(1+n/2\)
and scale \(1-r^2\). The signed coefficient in mode \(m>0\) is
\(\sin(\pi m q_i)/(\pi m)\); the mode zero coefficient is \(q_i\).
The complex conjugate modes give the factor two for \(m>0\).
The normalized Bessel coefficient in the degree-\(n\) head is
\[
 b_{n,m}=\frac{\Gamma(1+n/2)^2}
                  {((n-m)/2)!((n+m)/2)!},
 \qquad m\equiv n\bmod 2 .
\]
This follows by expanding the angular exponential and the radial
Gaussian density. By log-convexity of the gamma function
\(b_{n,m}\le1\), and circular Parseval of the individual arcs
gives total angular squared norm one at each radius. Jensen
under the radial Gamma probability therefore bounds the entire
positive head beyond degree \(N\) by \((1+r)r^{N+1}\).
This use of Parseval permits arcs for different labels to overlap.

The replay uses \(N=115\) and 64 subdivisions of each of the
twelve equal survival panels. It encloses the labelled circle
coefficients as signed intervals on those panels and multiplies
by the directed Gamma probabilities before squaring the integrals.
For each correlation slab it bounds the arc energy at the upper
rate and the simplex energy at the lower rate. Both are monotone
by the OU Hermite expansion. Including the width debit, the smallest
margin of the six slabs is greater than \(0.00171\).
There is no radial-state grouping or projected-head error in this
comparison.

[Directed width region replay](check_three_cell_d900_anchored_width_neighborhood_0920.py)
· [Physical probe location](check_three_cell_d900_anchored_width_obstruction_0920.py).

### Numerical test outside the certified neighborhood

A bounded aligned-arc search used 107 survival panels, exact panel
integrals of the two physical probes, and common ordinary balance.
One feasible floating-point profile at \(.920\) had physical head
approximately \((.21199,.10773;.10085,.05240)\), radial
\(L^2(\nu)\) distance \(.03028\) from \(q\), and aligned-arc gain
about \(-.01689\). This was a trial point, with no global optimization
claim. It gives a control outside (AL17).

Fix that profile for a matched angular relaxation test. Retain the
label probabilities on all bin pairs, the local and full covariance
matrices, the first-panel signed (AL13) rows, and the (AL14) pair
caps. The 14-state model gave a grouped head about \(2.78463\).
The full ungrouped interpolation debit does not apply to this head:
the grouped square-root debit is about \(0.01636\), of which over
\(0.0128\) comes from the merged panel \(2\le\sqrt t\le3.15\).
The corrected comparison was about \(2.83949\).

Appending the seven missing radial polynomial directions removed
the grouped-head transfer. A covariance budget alone then gave
about \(2.88607\) because angular energy in the appended signed
directions was weakly constrained. Adding (AL13) and the shared
absolute radial-norm cap to the exact-probe residual directions
brought the numerical comparison to \(2.78810\), versus \(2.77116\)
required at contact. Some four-state cuts were still outstanding.
The earlier grouped incumbent also fails (AL18), with the third
largest covariance-adjusted eigenvalue exceeding \(0.0016\) in
mode three in the scaled state frame. These numerical tests fix
one width law. They do not impose the full oriented centroid
and phase constraints on the same latent angular columns or
exclude an additional moment region.

The [adaptive two-probe price (PA1)](THREE_CELL_D900_ADAPTIVE_PILOT_PRICE_0920.md)
now gives a direct exclusion of the complete fibre of this trial and
a larger quadratic head region. Its proof covers all widths and
angular assignments represented by those four probes.

## Scope of the .920 continuation comparison

[Unrestricted frontier and exhaustive checkpoint split](THREE_CELL_COVERAGE.md).

The unconditional [right continuation](THREE_CELL_D900_RIGHT_CONTINUATION.md)
ends at \(.89200002\). The .920 regional comparisons concern a common
physical frame with the two
[fixed labelled probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).
The [far corner](THREE_CELL_D900_CORNER_COMPLETE_0920.md) covers every
second head over its listed first-head triangle. In the first rectangle
\([.208,.229]\times[.106,.125]\), the
[negative ray](THREE_CELL_D900_NEGATIVE_RAY_COMPLETE_0920.md)
covers \(x_2\le0\), and the
[upper positive ray](THREE_CELL_D900_POSITIVE_RAY_HIGH_0920.md)
covers \(x_2\ge0,\ y_2\ge.14\). Thus the unsettled part of this
rectangle within the inherited ray support lies in
\[
 x_2>0,\quad y_2<.14,\quad y_2-5x_2/9\ge-.230,\qquad
 R-2C+R_q>1/40000.
\]
Within these inequalities, first remove the complete
[adaptive price sublevel](THREE_CELL_D900_ADAPTIVE_PILOT_PRICE_0920.md)
and all profiles meeting the
[cross-width exception reserve](THREE_CELL_QUARTER_WIDTH_SWITCHES.md).
Also remove the complete
[positive price corridors](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md),
[signed axial caps](THREE_CELL_D900_SIGNED_MIDDLE_0920.md),
[observer gates](THREE_CELL_D900_OBSERVER_GATE_INCLUSION_0920.md),
[southern directional regions](THREE_CELL_D900_SOUTHERN_DIRECTIONAL_0920.md),
and the regions of the
[oriented winner and shared Gram theorem](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md)
when their respective hypotheses hold. These are restrictions on
augmented data of the same candidate, so taking the complement in the
four-coordinate physical head alone would remove unproved cases.
The separate first rectangle \([.172,.201]\times[.166,.196]\)
is [completely covered](THREE_CELL_D900_CENTRAL_PHASE_PRICE_0920.md)
for every second head and angular realization throughout the band.
Also remove the three connected families of actual width laws and
their neighborhoods in the [width hull comparison](THREE_CELL_D900_WIDTH_HULLS_0920.md).
The [mixed marginal comparison](THREE_CELL_D900_LABELLED_MARGINALS_0920.md)
gives an independent directed spectral exclusion on the fitted-law
tube throughout \([.91999,.92001]\). The
[common width moment comparison](THREE_CELL_D900_PROFILE_MOMENT_FIBRE_0920.md)
extends that labelled dual across \([.892,.92006]\) when its
shared width score and measured state errors satisfy (AL27) or
(AL28). These tests can hold far from the fitted law in width distance.
The [tilted radial trace comparison](THREE_CELL_D900_TILTED_TRACE_0920.md)
excludes all ordinary balanced partitions with \(G(p)\le0\)
throughout \([.892,.920]\), with a uniform positive deficit on
the ordered first physical rectangle. It also applies on the separate
central branch wherever the same trace inequality holds. The same
comparison gives the direct high-trace width neighborhood (TT2)
of radius \(.13\) around an exact adverse-score reference.

The [two-end trace tests](THREE_CELL_D900_TWO_END_TRACE_0920.md)
add three price regions throughout \([.892,.920]\) by retaining
both endpoint width floors and a negative covariance debit.
The [cyclic mean comparison](THREE_CELL_D900_CYCLIC_MOMENT_FIBRE.md)
covers the entire finite linear moment regions of two more
reference laws through .995 and .997, respectively. It allows
arbitrarily large width variation consistent with those
observations. The [annular score-price test](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md#annular-price-quantile-exclusion-past-the-width-hulls)
also excludes a measured winner region throughout
\([.91999,.92001]\), using the observed labelled dipole in
the same physical frame. The [annular mean winner test](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md#radial-mean-separation-forces-a-pure-core)
imposes a further joint constraint on core occupancy, annular mass
and the radial mean score at all rates in \([.892,.922]\).
The [fixed-probe basin](THREE_CELL_FIXED_D900_WIDTH_BASIN.md) covers
arbitrary widths when the squared first-probe magnitude is at most
\(E_\ell/54\), or its magnitude is at most \(10^{-360}\).

The [same-angle annular switch](THREE_CELL_D900_TWO_ANNULUS_SWITCH_0920.md)
uses the two widths and a signed mean score derivative on the
same partition. When the .84 occupancy and score gates hold,
it adds a lower bound on four odd residue diagonals to the
joint AL15–AL18 covariance model. Its .90 gate excludes every
angular realization of the measured widths. These gates also
apply to the pure-core branch.

The [width-aware derivative budget](THREE_CELL_D900_TWO_ANNULUS_SWITCH_0920.md#count-the-angular-derivative-on-the-same-widths)
also applies when the same fixed probes do not carry sufficient
odd-energy information. The
[four-fifths companion cutoff](THREE_CELL_D900_ORIENTED_WINNER_AND_GRAM_0920.md#circular-occupancy-with-variable-companions)
gives a separate logarithmic bound on linked mixed central radii.
The quarter-width and mixed-palette comparisons in the ledger
give additional direct comparisons through the endpoint for
the indicated families. Continuous priced width responses
provide a reduction of the aligned-arc maximization.

On the first rectangle a remaining candidate must satisfy the
displayed ray and anchor inequalities and evade the listed
augmented-data restrictions. In particular it lies outside the
width hulls and their applicable tubes, outside (TT2), and
outside both (AL27) and (AL28). It has \(G(p)>0\) in (TT1),
\(G_j(p)-N_j(p)>.0009\) for every two-end trace test (TE1),
and fails at least one applicable linear moment bound (MC1)
for each cyclic reference. At rates in the annular winner band
it must also fail the new oriented score-price test and obey its
shared first-residue bound (AW2) whenever the radial predicates hold.
It must satisfy the radial disjunction (AW4), or its consequence (AW5)
where applicable, throughout the wider annular mean winner band.
A full continuation still needs to cover this low-ray complement
and the unclassified feasible first heads, or prove that actual
right contacts reduce to the covered geometry. The four
physical head coordinates alone cannot identify the residual domain.
