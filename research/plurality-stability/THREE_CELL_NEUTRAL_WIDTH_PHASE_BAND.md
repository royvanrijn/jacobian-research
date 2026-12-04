# A fixed one-third width and two opposite deviations near correlation .90

Let \(r\in[.8985,.9028]\) and let \(A\) be a balanced planar
three-cell partition. Suppose that, after one fixed relabelling,
its circular masses are
\[
           p(R)=(1/3+v(R),\ 1/3-v(R),\ 1/3)
\]
for almost every physical radius \(R\). The simplex strictly
improves stability in either of the following cases, with
\(v\) nonzero on positive radial measure.

- \(|v(R)|\le17/100\) for almost every radius, with arbitrary
  amplitude and sign.
- \(|v(R)|=b\) for a fixed \(0<b\le1/3\), with arbitrary radial
  sign sets.

The angular assignments can be arbitrary in both cases.
In the fixed-amplitude case the upper bound also applies to the
independently aligned arc envelope and gives a stability gap
greater than \(.003(2b)^2\).
At \(v=0\) the equal-width angular comparison gives simplex
optimality and equality rigidity.

## Shared angular cap with a fixed one-third width

For two radial parameters with deviations \(v,w\), denote the
first cyclic Fourier vectors of their actual labels by \(u_i,z_i\).
Their caps \(a_i,b_i\) are the sines of their widths times \(\pi\),
divided by \(\pi\). In consecutive arc templates with these caps,
the first two center directions can be chosen to be \(0\)
and \(2\pi/3\) for both templates. Their separation
is independent of \(v,w\) because the sum of the first two
widths is \(2/3\).
The third center directions are \(4\pi/3-\pi v\) and
\(4\pi/3-\pi w\).

Write \(l_i=b_i/a_i\). For the closing-triple bound (DG26) the
numerator \(l^\mathsf T G(a)l\) is the square of the norm of
the sum of the capped vectors with lengths \(b_i\) and the
first template's directions. Closure of the second template,
with the same first two directions, gives
\[
                   l^\mathsf T G(a)l
        =4a_3^2\sin^2\!\big(\pi(v-w)/2\big).
\]
Here \(a_3=b_3=\sqrt3/(2\pi)\).
The validator bounds the denominator of (DG26), taking the better
of both orientations, on an exact \(96\times96\) subdivision of
\([-17/100,17/100]^2\). The chord inequality gives
\(\sin(\pi|v-w|/2)\ge(\sin(\pi b)/(2b))|v-w|\) for
\(|v|,|w|\le b=17/100\). The resulting directed inequality is
\[
          \sum_i a_i b_i-\sum_i u_i\cdot z_i
                               \ge 2\gamma(v-w)^2,\qquad
          \gamma=4/125.                                      \tag{NW1}
\]
It uses the actual angular vectors of both slices.
[The exact first-mode closure estimate (DG26)](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#an-explicit-correction-for-angular-moment-closure)

For the unnormalized angular parameter \(\kappa\), the zonal kernel
\(e^{\kappa z}-\kappa e^{-\kappa}z\) is nondecreasing on
\([-1,1]\). Apply circular rearrangement to it. Its constant
part has the same pairing for both the actual and rearranged
slices. The separated cosine term, by (NW1), lowers the arc
comparison by \(2\gamma\kappa e^{-\kappa}(v-w)^2\).

## Radial comparison for arbitrary deviations through \(17/100\)

Write \(F_\kappa''(x)=e^{\kappa\cos x}\), take the even primitive
\(F_\kappa\) with \(F_\kappa(0)=0\), and set \(a=2\pi/3\).
For \(x=v+w\) and \(y=v-w\), the exact arc difference on the
two nonconstant labels is
\[
 \frac{F_\kappa(a+\pi x)+F_\kappa(a-\pi x)-2F_\kappa(a)
            -2F_\kappa(\pi y)+2F_\kappa(0)}{2\pi^2}.
\]
The two positive curvature terms have sum
\[
 e^{\kappa\cos(a+t)}+e^{\kappa\cos(a-t)}
  =2e^{-\kappa\cos(t)/2}\cosh\!\big(\sqrt3\kappa\sin(t)/2\big).
\]
This is nondecreasing for \(0\le t\le2\pi/3\): for
\(t\ge\pi/2\) use \(\sin(t)\ge-\sqrt3\cos(t)\) in its
derivative and \(\cosh\ge\sinh\). For the two negative terms,
\(e^{\kappa\cos t}\) is nonincreasing on the relevant interval.
Writing \(s=2\pi b\), the Taylor upper comparison is therefore
\[
 \frac12\left[P_\kappa(v+w)^2-
                (N_\kappa+4\gamma\kappa e^{-\kappa})(v-w)^2\right],
 \tag{NW2}
\]
with
\[
 \begin{split}
 P_\kappa&=\int_0^1(1-t)
      [e^{\kappa\cos(a+st)}+e^{\kappa\cos(a-st)}]\,dt,\\
 N_\kappa&=\int_0^1 2(1-t)e^{\kappa\cos(st)}\,dt .
 \end{split}
\]
This uses the positive rearrangement penalty on the same pair of
radial deviations. All sums use ordinary balance of \(v(R)\).

The checker divides the Taylor parameter into 12 intervals.
For \(P_\kappa\), upper bound each cosine by its chord
plus \(s^2/(8\cdot12^2)\). The convex exponential is bounded
by its own chord after this step, with the exact two endpoint
weights of \(2(1-t)\,dt\). Enlarging a negative exponential
coefficient to \(-.99\) when needed preserves the pointwise
direction of the bound. For \(N_\kappa\), the cosine lower chord
and Jensen give one lower exponential term in each interval.
The normalization of both mixtures is one.

In the radial variable \(\xi=R/\sqrt{1-r^2}\), write \(P^+\)
and \(N^-\) for those mixtures and let \(J_r\) be the row of
\(N^-+4\gamma\kappa e^{-\kappa}-P^+\) under the Rayleigh
measure. Expanding (NW2) gives the operator numerator with
kernel \(N^-+P^++4\gamma\kappa e^{-\kappa}\) and denominator
\(\int J_r v^2\). Use the same projected radial certificate as
in the equal-pair comparison, with the scalar balance probe and
a reciprocal lower-row density multiplier 3. The exact
22 closed rate slabs verify a centered upper bound below
\(2499/2500\) for every \(r\) on the band. The verified lower
row is positive for every positive radius, giving strictness
for nonzero \(v\).
[The phase kernel and radial enclosure](THREE_CELL_EQUAL_PAIR_PHASE_WIDTH_COMPARISON.md)

## The entire fixed-amplitude sign branch

Suppose \(v=\pm b\), \(0<b\le1/3\), and write \(J=+\) or
\(-\) for its sign. Ordinary balance gives equal radial sign
probabilities. The self-pair mass profile picked at a single
radius is an arc template \(U_+\) or \(U_-\). In a two-radius
comparison the two templates have the same self-pairing, since
they differ by a label permutation. The cross pairing loses the
quadratic norm of the indicator of the difference of the
centered arcs of widths \(1/3+b\) and \(1/3-b\).
The zeroth Fourier component of this indicator is \(2b\).
Its first coefficient has modulus \(\sin(\pi b)/\pi\).
Thus the loss on a sign switch is at least
\[
              (2b)^2\left[1+\tfrac{17}{50}
                                  \frac{I_1(\kappa)}{I_0(\kappa)}\right].
                                                                  \tag{NW3}
\]
Here \(\sin(\pi b)/b\) decreases on the range, and
\(2\sin^2(\pi/3)/(\pi^2(2/3)^2)>17/50\). All discarded
angular terms in this squared norm are nonnegative.

For the balanced binary mask of the signs, let \(W_{2j}\)
denote the sum of the two squared radial Hermite coefficients
at degree \(2j\). Their sum for \(j\ge1\) is \(1/2\).
The joint head bound
\[
                 (531/1000)^2 W_2+(71/200)^2 W_4< .081
\]
is verified by a two-dimensional support comparison. In a unit
direction the support of the single balanced coordinate is bounded
by \(s/2+\int(aL_1+bL_2-s)_+\,d\nu\) at any dyadic price \(s\).
The verifier integrates this quadratic envelope by exact
polynomial-exponential primitives, using directed root intervals.
Two faces of the square suffice by sign symmetry after complementing
the binary assignment. The support at each convex cell follows
from the two endpoint bounds against the normalized center
projection. The price proposals are evaluated by directed
arithmetic. Doubling the squared support accounts for both labels.

On each of 12 closed rate slabs, this gives a lower bound \(D_0\)
on the probability of a sign switch. Use the degree-six tail
rate at the upper endpoint and bound the two positive head
coefficients \(r^2-r^6,r^4-r^6\) at the lower endpoint.
Retain the first angular part of (NW3) with the same switch
indicator. At a physical radius threshold \(a_j=j/100\),
the switch probability on pairs for which both radii exceed
\(a_j\) is at least \(D_0-2(1-e^{-a_j^2/2})\).
The increasing-ratio bound \(I_1/I_0\ge(\kappa/2)e^{-\kappa^2/4}\)
then gives a directed angular lower step function with 38 steps.
[The shared switch layer calculation (HB3)](THREE_CELL_HALF_BINARY_RADIAL_COMPARISON.md)

The self-pair excess divided by \((2b)^2\) is the Taylor average
of the paired positive curvature of the exact Gaussian angle
density, with weights \((1-t)/2\). The conditional monotonicity
above bounds it by its value at \(b=1/3\).
For the angular difference \(\theta\), the density relative to
circle probability measure is
\[
 (1-r^2)\left(\frac1{1-c^2}
       +\frac{c(\pi/2+\arcsin c)}{(1-c^2)^{3/2}}\right),
             \qquad c=r\cos\theta .
\]
This formula and positivity and monotonicity of the expression
in parentheses follow by integrating the exact two-radius
Mehler density.
[Angle density in the fixed-palette comparison](THREE_CELL_HALF_BINARY_RADIAL_COMPARISON.md)
On each slab take the upper prefactor and the upper argument
of that monotone function. Weighted rectangles give the
self-pair bound. Subtracting the normalized self excess
from the sum of the two switch charges leaves a directed
positive margin above \(.00324\) on the full band.

The ordinary comparison also excludes every balanced width
profile within integrated width total variation
\(.0015(2b)^2\) of a balanced fixed sign profile. Indeed we can
match the widths by changing exactly their total variation of
label mass on each circle. A change of mass \(D\) changes stability
by at most \(2D\), by coupling the affected Gaussian observation
pairs. If the nearby fixed sign profile is unbalanced, repair
its sign proportions by flipping a set of radii carrying just
the excess sign mass. Ordinary balance of the true profile bounds
this additional total variation by the first discrepancy. Thus
\(.00075(2b)^2\) suffices in the unbalanced-template comparison.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_neutral_width_phase_band.py --workers 4
.venv/bin/python -B research/plurality-stability/check_three_cell_fixed_opposite_widths.py
~~~
