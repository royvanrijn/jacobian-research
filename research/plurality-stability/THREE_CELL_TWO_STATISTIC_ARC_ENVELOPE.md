# Exact aligned arc bounds from two width statistics

Let \(p,q\in\Delta_3\) and \(b=(1/3,1/3,1/3)\).
For a nondecreasing convex angular kernel \(k(z)\) on
\([-1,1]\), write \(F_k\) for the even primitive with
\(F_k(0)=F_k'(0)=0\) and \(F_k''(v)=k(\cos(\pi v))\).
The sum of independently aligned arc pairings is
\[
 L_k(p,q)=\frac12\sum_i
              [F_k(p_i+q_i)-F_k(p_i-q_i)] .
\]
This holds with the unnormalized Mehler angular kernel, as in
[AP1](THREE_CELL_SHARP_ALIGNED_PAIR.md).

We give one explicit pair \(p^*,q^*\) that maximizes \(L_k\)
for **every** such kernel subject to the same two statistics
\[
  U=\big|(p+q)/2-b\big|^2,\qquad D=|p-q|^2.
\]
The two-statistic maximum is an outer comparison for actual
angle assignments by circular rearrangement. Retaining
orientation information in just the first two shifted cosine
powers restores strictness for the specified 48-ring adverse
profile at \(0.95\) and \(0.97\), where the exact two-statistic
maximum alone exceeds the simplex.

## The joint optimizer

Write the ordered midpoint entries as \(x\le y\le z\). At
fixed \(U\) the possible midpoints have the parametrization
\[
 \begin{split}
 \ell&=\max(0,1/3-\sqrt{2U/3}),\qquad u=1/3-\sqrt{U/6},\\
 x&\in[\ell,u],\qquad
 y,z=\tfrac12\bigl(1-x\mp\sqrt{2U-1/3+2x-3x^2}\bigr).
 \end{split}
\]
The function \(y(x)\) is nonincreasing and \(z(x)\) is
nondecreasing. Define
\[
 D_{\max}(x)=
 \begin{cases}
  12U+8x-16x^2,&z\le1/2,\\
  16/3+4U-8z,&z\ge1/2 .
 \end{cases}                                                \tag{TS1}
\]
Choose the smallest \(x\) with \(D\le D_{\max}(x)\).
If \(D\le D_{\max}(\ell)\), it is \(\ell\). Otherwise it is
\[
                      \frac{1-\sqrt{1-D+12U}}4.
\]
At this \(x\), set \(s^*=(x,y,z)\) and
\[
 B=\min(\sqrt{D/2},2y),\qquad
 A=\frac{\sqrt{2D-3B^2}-B}{2},\qquad
 v^*=(A,B,-A-B).
\]
Then \(p^*=s^*+v^*/2\), \(q^*=s^*-v^*/2\).

To verify (TS1), the differences \(v_i=p_i-q_i\) satisfy
\(\sum v_i=0,\ |v_i|\le2s_i\). Maximize their squared norm
over this plane section of a box. If \(z\ge1/2\), the two
smaller coordinates may both take their maximal value with the
same sign. The bound on the third coordinate allows this, and
the maximum is \(4[x^2+y^2+(x+y)^2]\).
If \(z\le1/2\), at a vertex two coordinates are saturated
with opposite signs. The largest value uses the two largest
midpoint entries: \(8(z^2+y^2-yz)\) exceeds
\(8(z^2+x^2-zx)\) by \(8(y-x)(1-2z)\), and exceeds
the value for \(x,y\) as well.
Substitution gives (TS1). When \(D>D_{\max}(\ell)\), feasibility
requires the increasing branch \(x<1/4,z<1/2\), since the
second branch decreases as \(x\) grows and the branches agree
at \(z=1/2\). Solving its quadratic yields the displayed root.

For the midpoint write \(f(w)=F_k(2w)/2\).
At ordered distinct entries \(x<y<z\) with sum one,
\[
 f''(w)\ge f''(y)\quad(w\in[x,y]),\qquad
 f''(w)\le f''(y)\quad(w\in[y,z]).
\]
Indeed \(y\le1/2\), \(z\le1-y\), and \(k\) is nondecreasing.
Thus \(f'[x,y,z]\le0\), since it compares the two secant
slopes of \(f'\). Along the ordered fixed-\(U\) curve the
derivative of \(\sum_i f(s_i)\) with respect to \(x\) is
\((x-y)(x-z)f'[x,y,z]\), so it is nonpositive.
The endpoints follow by continuity.

For the difference write \(w_i=v_i^2\).
Then \(\sum_i w_i=D\), \(\sum_i w_i^2=D^2/2\).
The function \(H(w)=F_k(\sqrt w)\) has
\[
            H'(w)=\tfrac12\int_0^1 k(\cos(\pi t\sqrt w))\,dt .
\]
It is convex because the inner cosine is convex in \(w\)
on \([0,1]\) and \(k\) is convex and nondecreasing.
Consequently \(H'[w_1,w_2,w_3]\ge0\), so the analogous
derivative shows that \(\sum_i H(w_i)\) increases with
the smallest squared difference. The ordered magnitudes are
\((A,B,A+B)\). When \(A\) increases at fixed \(D\) with
\(0\le A\le B\), \(B\) decreases and \(A+B\) increases.
To test feasibility, match increasingly ordered magnitudes
to increasingly ordered midpoint entries. Any other feasible
matching implies this sorted one, by interchanging inversions.

For fixed \(x\) the smallest feasible \(A\) uses
\(B=\min(2y,\sqrt{D/2})\). Indeed the constraint from \(2y\)
forces this lower bound on \(A\). Taking the smallest such
\(A\) helps both of the remaining constraints \(A\le2x\)
and \(A+B\le2z\). This choice minimizes the difference cost.
Also, as \(x\) increases, \(y(x)\) decreases, so the smallest
feasible \(A\) can only increase. The midpoint maximum and the
difference minimum among feasible choices of \(x\) therefore
both occur at the first feasible \(x\). This proves the joint
formula.

Without imposing joint feasibility the separate scalar extrema
are at \(x=\ell\) and \(A=0\). They give a weaker outer
bound and need not be attained together. Their equality laws
are described below.

## Two orientation terms

Let \(k=e^{az}\), \(a>0\), and \(K_j(z)=(1+z)^j\).
The remaining kernel after subtracting
\(e^{-a}(1+aK_1+a^2K_2/2)\) is nondecreasing and convex
on \([-1,1]\), by differentiating the exponential remainder.
Constant angular terms have identical value at every pair
with the same \(U,D\), since \(\sum_i p_i q_i=1/3+U-D/4\).
Using the same optimizer for the remaining kernel gives
\[
 \begin{split}
 L_k(p,q)\ \le\ L_k(p^*,q^*)&-ae^{-a}
          [L_{K_1}(p^*,q^*)-L_{K_1}(p,q)]\\
 &-\tfrac12 a^2e^{-a}
          [L_{K_2}(p^*,q^*)-L_{K_2}(p,q)] .
 \end{split}                                               \tag{TS2}
\]
Both bracketed losses are nonnegative by the joint formula.
They retain the orientation of the actual widths through
the first two harmonic terms. The \(m\)-th nonconstant term
of an aligned pair is a sum of the three products
\(\sin(m\pi p_i)\sin(m\pi q_i)/(m\pi)^2\).
The coefficients of those terms in \(K_j\) are
\(2^{1-j}\binom{2j}{j-m}\).

In the [exact 48-ring shifted width fixture](three_cell_shifted_midpoint_trial.json),
the two-statistic comparison and the orientation refinement
have the following directed bounds. Each comparison is
relative to the full simplex stability.

| Correlation | Two-statistic surplus lower bound | Orientation reserve lower bound | Refined upper bound |
|---:|---:|---:|---:|
| .95 | .0001720 | .0011487 | -.0009767 |
| .97 | .0006731 | .0009737 | -.0002997 |

For replay, at each pair of radial panels use their exact
gamma masses at each polar degree. Include all \(m\le64\)
through degree 720. The remaining cosine weights in each
retained degree are multiplied by \(3/(\pi(65))^2\)
to bound the absolute angular tail. The radial remainder uses
\(b_n\le (n+1)(1-r^2)r^n\) and the upper bound one on the
absolute angular agreement against \(\cos^n\theta\).
For \(a^j e^{-a}/j!\) the polar coefficients are
\((-1)^{n-j}\binom{n}{j}\) for \(n\ge j\).
Each orientation gap against \(K_j\) lies in \([0,2^j]\).
Thus for both restored modes together, the tail beyond
degree 1240 has absolute value at most
\(2(1-r^2)\sum_{n>1240}(n+1)^3 r^n\).
The scalar formula uses the exact rational \(U,D\) to choose
the feasible branch at \(x=\ell\).
This example concerns a specified width profile.

[Directed replay](check_three_cell_two_statistic_arc_envelope.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_two_statistic_arc_envelope.py

## Width laws attaining both separate scalar bounds

Let \(q\) be an interior positive Gaussian correlation and let
\(p:(0,\infty)\to\Delta_3\) be a measurable width profile with mean
\(b=(1,1,1)/3\) under \(d\nu(t)=e^{-t}dt\).
Take the independently aligned-arc midpoint and difference comparison
where **each** is optimized separately at fixed \(U=|(p+p')/2-b|^2\)
and \(D=|p-p'|^2\), respectively.
The zero-deficit profiles for this comparison have the following
width laws, up to a single permutation of labels:

1. Constant \(b\).
2. The law supported on
   \[
   e_3,\quad (0,s,1-s),\quad (s,0,1-s),\qquad 2/3\le s\le1,
   \]
   with weights \(1-2/(3s),1/(3s),1/(3s)\), respectively.

Here zero deficit means equality in the **separate** fixed-\(U\)
midpoint and fixed-\(D\) difference inequalities for almost every
radial pair under the exact Mehler pairing. It does not characterize
equality of a joint envelope that imposes both invariants at once.
The second case cannot be the width law of an actual global maximizer.

For the von Mises kernel the two divided differences in the
proof above have strict signs away from tied arguments.
Thus separate equality of the midpoint requires the extremal
midpoint at \(x=\ell\), and separate equality of the difference
requires one coordinate of \(p-p'\) to vanish. These conditions
hold also at \(U=0\) and \(D=0\) with the corresponding
degenerate triples.

### Classifying the profile laws

Let \(B\) be the support of the probability law of \(p(t)\).
The above equality conditions are continuous, independent of
\(\lambda>0\), and their weighted integrands are nonnegative.
The Mehler radial density is positive on \((0,\infty)^2\).
Consequently zero integral implies that both conditions hold for
every pair of points in \(B\). Taking equal points also shows that
each point of \(B\) is an extremal midpoint vector for its own norm.

Any distinct \(P,Q\in B\) share a coordinate. Suppose they share
coordinate 1. A third point outside that coordinate line must
share either coordinate 2 with \(P\) and coordinate 3 with \(Q\),
or vice versa. The two candidate points have all three coordinates
different and cannot both belong to \(B\). An outside point also
precludes additional points on the original line, because a point
on that line must agree with the outside point in coordinate 2
or 3. Thus \(B\) lies in one coordinate line or has at most three
points.

An interior midpoint-extremal vector unequal to \(b\) has form
\((x,y,y)\) up to labels, with \(0<x<1/3<y<1/2\) and \(x+2y=1\).
It cannot share a coordinate with \(b\). Two distinct interior
vectors of this form can share a coordinate only if their larger
coordinates agree and their smaller coordinates are in different
positions. Their midpoint then has two equal **smaller**
coordinates, so it is not extremal.
A boundary vector sharing the smaller coordinate \(x\) with
\((x,y,y)\) is \((x,0,1-x)\) or \((x,1-x,0)\), and neither
pair midpoint has two equal larger coordinates.
If a boundary vector shares the larger coordinate \(y\) in
position 2, the options are \((0,y,1-y)\) and \((1-y,y,0)\).
The first gives midpoint \((x/2,y,1/2)\), not extremal.
The second has extremal midpoint only if
\((x+1-y)/2=y\), namely \(y=2/5,x=1/5\).
Hence the only compatible boundary choices of a nonconstant
interior vector are \((3/5,2/5,0)\) and \((3/5,0,2/5)\), paired
with \((1/5,2/5,2/5)\). The two boundary choices have midpoint
\((3/5,1/5,1/5)\), not extremal, so at most one can occur.
Neither remaining pair has mean \(b\).
Thus no nonconstant interior vector occurs in a balanced
zero-deficit law.

If \(b\) occurs along with a boundary point it must share a
coordinate, so the boundary point is \((1/3,0,2/3)\) up to labels.
Its midpoint with \(b\) has three distinct positive coordinates,
which is impossible. It remains to classify purely boundary
support. A coordinate line supporting a balanced law fixes that
coordinate to \(1/3\), giving the two points
\((1/3,0,2/3),(1/3,2/3,0)\) with equal weights, already case 2.

Otherwise the boundary support has three points. If two share a
zero coordinate, write them as \((0,x,1-x)\), \((0,y,1-y)\) with
\(x<y\). The third point must be \((y-x,x,1-y)\), so for it to be
on the boundary either \(x=0\) or \(y=1\). These give case 2.
Balance fixes the weights and forces \(s\ge2/3\). All pair
midpoints in this family are extremal: pairs including \(e_3\)
have boundary midpoints, and the other midpoint is
\((s/2,s/2,1-s)\) with the smaller coordinate \(1-s\).
If no pair shares a zero coordinate, the three zero coordinates
are different. The shared nonzero coordinates then force the
three vectors to be the permutations of \((0,1/2,1/2)\).
Their cross midpoints are not extremal. This completes the
classification.

### Excluding the nonconstant law at an actual maximizer

Suppose an actual maximizing partition has the second width law,
with the two non-pure types at radial sets \(C,D\) and the pure
type at \(E\). Their masses are the weights above. Its aligned-arc
comparison is attained by an ordinary partition \(B\): use one
fixed sector of angular width \(s\), labeled 1 on \(C\), labeled 2
on \(D\), and labeled 3 on \(E\); label its entire angular
complement by 3. Each label separately realizes its centered-arc
pairing after a fixed label-dependent rotation. Thus \(B\) is
also a global maximizer. Its three centroid vectors lie on the
common sector axis. This already contradicts the
[directed centroid rank bound](THREE_CELL_ONE_DIMENSIONAL_BAND.md)
throughout \([.88,.97]\). The following argument applies for every
interior positive correlation.

For \(s<1\), fix a boundary ray of the sector with unit direction
\(e\). At each radius in \(C\) where the winner inequality holds
angular-almost-everywhere, the adjusted scores of labels 1 and
3 agree on the ray, by continuity and taking angular limits
from both sides. At the corresponding radii in \(D\), labels
2 and 3 agree there. Each set of radii has positive measure.
The score differences along the signed coordinate \(xe\) are
real analytic. Both equalities thus extend to the full line.
Their sum with the identity \(\sum_i T_q1_{B_i}=1\) forces
\(T_q1_{B_3}\) to be constant on the line.

For \(x>0\), compare the smoothed label-3 score at \(xe,-xe\).
Its full radial part on \(E\) cancels. Its part on \(C\cup D\)
has positive radial density times the angular integral
\[
 \int_0^{2\pi(1-s)}\sinh(A\cos\theta)\,d\theta,\qquad A>0.
\]
This integral is positive: it rises on \([0,\pi/2]\), then
decreases to zero at \(\pi\), and \(0<2\pi(1-s)<\pi\).
The radial integral is strictly positive because \(C\cup D\)
has positive mass. This contradicts constant score.
For \(s=1\) all three labels are radial, violating the established
positive individual radial impurity bound.

There is also a compactness consequence. Fix a compact correlation
band inside \((0,1)\) and \(a>0\). Among actual planar maximizing
partitions with \(\int|p-b|_1d\nu\ge a\), the integrated deficit
from the two separate scalar envelopes has a positive infimum,
provided that class is nonempty. To see this, take a weak-\(L^2\)
subsequence of balanced label indicators along correlations
converging to an interior point. Compactness of the OU operator
and uniform operator norm continuity on the band show that the
limit is a balanced fractional maximizer. Any fractional
maximizer must be ordinary: on a positive-measure set of two
interior label fractions, choose a nonzero bounded, mean-zero
two-label perturbation with both signs admissible. Strict
positivity of the OU quadratic form on that perturbation
contradicts maximality of both signs. The original indicators
then converge strongly in \(L^2\), since their norms are fixed.
The widths converge in \(L^1\), and after a subsequence almost
everywhere. Fatou's lemma for the nonnegative scalar gap
integrand preserves any zero-limit deficit. The limit cannot
have width law \(b\) by the distance assumption, and the boundary
law was excluded above.

This last consequence is qualitative. It gives no explicit
lower margin or proof that the scalar upper comparison is
nonpositive on the rest of the profile space.
