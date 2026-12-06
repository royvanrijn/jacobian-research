# A positive angular penalty for two opposite-transfer width types

Two distinct radial width types already give a positive angular
compatibility cost when each type retains its own angular source.
The construction applies to a genuine common latent-kernel extraction
at finite Gaussian correlation. For equal type weights, the normalized
cost is bounded below by an explicit multiple of the angular blur
length, uniformly in that length. The multiplier is conservative
and does not give a new Gaussian optimality interval.

## A conserved mean in the grouped score relaxation

Use angles in turns, \(b=1/3\), \(0<L\le1/6\), \(L\le A\le b-L\), and the two types
\[
 p^-=(b-A,b+A,b),\qquad p^+=(b+A,b-A,b).
\]
The common angular box blur is \(k_L=L^{-1}1_{\{|\theta|\le L/2\}}\).
Give each radial type probability \(1/2\). For any actual assignment,
write \(v^\pm\) for the mean indicator of all slices in its type.
Define \(u^\pm=k_L*v^\pm\), \(U=(u^-+u^+)/2\). Independently
centered arcs yield scores \(V_i\) when the same blur and averaging
are applied. The objective gap is
\(\sum_i\int V_i^2-\sum_i\int U_i^2\).

Consider the relaxation imposing that \(u^\pm\) take values in
\(\Delta_3\), have exact individual means \(p^\pm\), and have
coordinate Lipschitz bounds \(1/L\) in the angular variable.
It uses only the individual convex order bounds
\(U_i\preceq_{\rm cx}V_i\) for the mean score \(U\).
These conditions are necessary for the actual grouped scores,
by differentiation of the sliding box and circular rearrangement.
They retain the two type means together, a constraint that the
aggregate-convolution example does not keep.
[Aggregate angular relaxation](THREE_CELL_ANGULAR_TRANSLATION_AGGREGATE_OBSTRUCTION.md)
· [Circle convolution rearrangement, Christ–Iliopoulou Theorem 1.1](https://arxiv.org/abs/1808.08368)

This grouped score relaxation has strictly positive objective gap.
Indeed, exact equality would force equality of all three scalar
laws by convex order. The second-moment difference of two
convex-ordered distributions in \([0,1]\) is twice the integral
of their nonnegative call-function difference. It vanishes only
when their call functions agree. For labels 1 and 2 the reference
law has continuous interior density \(4L\), from the two unit
transitions, and an atom of mass \(2(A-L)\) at \(1/2\), from
the plateaus between the two half-height ramps on each side.
It has mean \(b\). In particular
\[
              \int\min(U_i,1-U_i)=A,\qquad i=1,2.
\]
At either such label, write \(u^{\rm lo}\) and \(u^{\rm hi}\) for
its scores in the types where it has widths \(b-A\) and \(b+A\),
respectively. Since both scores are in \([0,1]\),
\[
  u^{\rm lo}\ge(2U_i-1)_+,\qquad
  \int(2U_i-1)_+=\int U_i-\int\min(U_i,1-U_i)=b-A.
\]
Their prescribed means force equality pointwise. Hence
\(u^{\rm lo}=(2U_i-1)_+\) and \(u^{\rm hi}=\min(2U_i,1)\).
The two grouped Lipschitz bounds give
\(\operatorname{Lip}(U_i)\le1/(2L)\), first separately below
and above \(1/2\), and then across by continuity. The law has
both zero and one in its range, so any such \(U_i\) must
spend at least \(2L\) away from \(1/2\) on each of two complete
transitions. Its continuous interior mass is exactly \(4L\).
Thus it has exactly two transitions, both linear of slope
magnitude \(1/(2L)\) except for possible pauses at \(1/2\).
The fixed label 3 has reference interior density \(2L\).
Its Lipschitz bound \(1/L\) gives the same conclusion with
two linear transitions of length \(L\). To see the transition
claim, take a path in each circle direction between a zero and
a one. In each path take a complete transition with no
intermediate zero or one. Each requires length at least the
reciprocal Lipschitz constant, ignoring any pauses at
\(1/2\). Thus both moving ramps saturate the bound away from
\(1/2\), and there is no additional excursion into the interior.
For label 3 this argument does not need to discard any pauses.

On the descending ramp of \(U_3\) the sum \(U_1+U_2\)
rises linearly at slope \(1/L\) from zero to one. Each
summand must rise at slope \(1/(2L)\), reaching \(1/2\) at
the end of that ramp. Neither summand can decrease before
its ascending ramp reaches one. Neither can leave \(1/2\)
upward during the ensuing zero plateau of \(U_3\), since the
other would still be at least \(1/2\). They must both pause
throughout the zero plateau. The next ascending ramp of \(U_3\)
then forces their sum to decrease, a contradiction. The zero
plateau has length \(1-b-L>0\).
Equicontinuity, boundedness and closedness of the constraints
give a positive minimum gap at each fixed \(L\) by compactness.

The same mean identity has an exact form away from saturation.
At either moving label the nonnegative split error
\(u^{\rm lo}-(2U_i-1)_+\) has integral
\[
                     \int\min(U_i,1-U_i)-A.                    \tag{TWA1}
\]
It is nonnegative by concavity and convex order.
The two scores in this split therefore share the same fixed
angular error budget.

## An explicit penalty for ordinary angular sources

This quantitative proof permits arbitrary fragmentation. Let a
fraction \(\lambda\in(0,1)\) of the radial law have type
\(p^-\), and the rest type \(p^+\). With \(\kappa_L=k_L*k_L\),
let \(A_k(F,G)\) denote the independent centered-arc angular
agreement minus the actual pair agreement of two circle
partitions \(F,G\) for any kernel \(k\). Then
\[
 \mathbb E_{R,S} A_{\kappa_L}(F_R,F_S)
 \ \ge\
 \frac{L}{24\cdot1200^3}
          \min\{\lambda^2,(1-\lambda)^2,2\lambda(1-\lambda)\}.    \tag{TWA2}
\]
The receiving radii \(R,S\) are independent draws from the group
law. In particular for equal weights the right side is
\(L/(96\cdot1200^3)\).

First consider a cross pair of consecutive arcs. Two such
partitions with opposite cyclic label orders can be brought to
the same order by reflecting the second partition, with no
decrease of agreement. Indeed their first angular moment triples
\((a_i)\) and \((b_i)\) are centered nondegenerate triples, and
the real linear map \(T a_i=b_i\) has negative determinant.
Choose a unit left eigenvector \(n\) for its negative real
eigenvalue. Reflecting \(b_i\) across \(n^\perp\) increases
or preserves each dot product \(a_i\cdot b_i\), and hence
decreases the center distances. Agreement of two arcs is
nonincreasing in center distance against an even decreasing
kernel, by layer cake. This argument also applies to the
flattened kernel below. [Reflection of opposite cyclic orders](THREE_CELL_EXACT_ANGULAR_SATURATION_RIGIDITY.md#large-angular-parameter-at-separated-widths)

Once the two orders agree, aligning the label-3 centers puts
both other center discrepancies at \(A\) in the same direction.
This follows from the width changes \(2A,-2A\) and the formulas
for adjacent arc midpoints. By joint reflection take the
positive direction. The optimizing relative rotation can
be chosen between the two alignments, leaving separation
\(h\) for label 3 and \(A-h\) for labels 1 and 2,
where \(0\le h\le A\). For any proposed rotation, the two
circular distances from the two alignments sum to at least
their separation \(A\). Some point on the short segment of
length \(A\) therefore decreases or preserves both distances.
For \(h\ge L\), both moving labels have zero deficit against
any of the kernels under consideration with support \([-L,L]\).
Moving back to \(h=L\) keeps their deficit zero and decreases
the remaining center discrepancy. Thus restrict to
\(h=\beta L\), \(0\le\beta\le1\).

In units of \(L\), the displacement law for \(\kappa_L\) has
density \(1-|z|\) on \([-1,1]\). For the moving labels the
independently centered arc overlap remains the smaller width
throughout this displacement interval. The shifted pair loses
\(L(1-\beta)^3/6\) for each of those two labels, by integrating
\(L(z-\beta)(1-z)\) on \([\beta,1]\).
The remaining label loses \(L(\beta^2-\beta^3/3)\) by the
same triangular-displacement calculation for equal widths.
The half-sum of either matched pair of widths is \(b\), so
displacements of size up to \(A+L\le b\) use the local
interval overlap formula with no circular wrap correction.
Consequently the minimum cross deficit for consecutive pairs is
\[
 L\min_{0\le\beta\le1}
 \left[\frac{(1-\beta)^3}{3}+\beta^2-\frac{\beta^3}{3}\right]
      =\frac23(1-1/\sqrt2)L.                                   \tag{TWA3}
\]
The optimizer is \(\beta=1-1/\sqrt2\).

For a general circle partition \(F\), let \(e_i\) be the
minimum symmetric difference of its label \(i\) with an
arc of width \(p_i\). If \(e_i\ge L/60\) for some label, its
self deficit against \(\kappa_L\) is at least
\[
                           \frac{L}{24\cdot1200^3}.              \tag{TWA4}
\]
To see this, the box-kernel step of (NC5) proves that the
self deficit for \(1_{\{|\theta|\le a\}}\) is at least
\(a^2/8\) if \(a\le\min(p_i,1-p_i)/36\) and \(e_i>18a\).
Apply it for \(0<a<L/1200\). The widths and complementary
widths are at least \(L\), and the triangular layer-cake
density is \(1/L^2\). Integrating gives (TWA4).
[Short box self inverse estimate (NC5)](THREE_CELL_NOISE_SCALE_ANGULAR_COHERENCE.md#an-algebraic-inverse-estimate-for-angular-rearrangement)

If all \(e_i<L/60\), fit minimizing arcs \(I_i\) and order
their centers cyclically. Their pair overlaps are at most
\((e_i+e_j)/2\) by the disjointness of the original labels.
Write the directed successive center gaps as
\((p_i+p_{i+1})/2+\gamma_i\); then \(\sum_i\gamma_i=0\).
Each negative gap correction is bounded by the corresponding
overlap. Indeed for a negative correction the directed distance
is less than \(1/2\), and the overlap is at least the gap
defect unless one interval contains the other. Containment
would give overlap at least \(L\) and is already impossible.
The sum of the negative parts of the \(\gamma_i\) is
therefore at most \(\sum_i e_i\).
A consecutive template of the same widths changes the three
fitted centers by offsets whose pair differences are the
three \(\gamma_i\) up to sign. Choose the common rotation
so that the median offset is zero. The sum of their absolute
values is at most \(\sum_i e_i\). Arc displacement changes
the indicator by at most twice its size. The sum of the
indicator distances of \(F\) from the consecutive template
is therefore at most \(3\sum_i e_i<3L/20\).
Changing one ordinary input to the pairing costs at most half
that sum, since each candidate score is in \([0,1]\).
For two such good slices the total cost is at most \(3L/20\).
Together with (TWA3), their cross deficit is greater than
\(L/25\).

Within either width type, positivity of the convolution-square
operator gives a pair deficit at least half the sum of
the two individual self deficits. For a cross pair, the sum of
its two individual self deficits and its cross deficit is at
least the right side of (TWA4). If either slice is not good,
use (TWA4) and nonnegative rearrangement deficits. Otherwise
use the cross bound \(L/25\). Average this alternative over the
cross pairs. The original complete pair deficit has weights
\(\lambda^2,(1-\lambda)^2,2\lambda(1-\lambda)\) available for
the two type-averaged self deficits and the cross deficit,
respectively. This proves (TWA2).

## Transport to a true latent Gaussian kernel

The common box can be replaced by an admissible interval of
positive-width layer-cake coefficients. For a fixed positive
latent radius, select a compact receiving group away from the
origin with both stated width types and positive masses.
Extract a common positive subdensity of the von Mises
layer-cake weights on lengths \([L,(1+\varepsilon)L]\), with
\(0<\varepsilon\le1/1200\), dominated by the available weights
at every receiving radius in the group. The remainder is
nonnegative and decreasing. The normalized extracted blur \(K\)
is an average of boxes of these lengths. The common extracted
pair kernel is \(K*K\). Its contribution in the full latent
comparison has the square of the extracted short mass and
the square of the receiving group probability as factors.
The radial law within the group determines \(\lambda\).
[Common layer-cake extraction](THREE_CELL_ANGULAR_TRANSLATION_AGGREGATE_OBSTRUCTION.md#a-positive-width-layer-cake-extraction)

Set \(\delta=\varepsilon L/2\) and
\(\kappa_{\rm flat}=\min(\kappa_L,\kappa_L(\delta))\).
The overlap of two uniform boxes of lengths \(\ell_1,\ell_2\)
has slope \(-1/(\ell_1\ell_2)\) for positive displacements satisfying
\(|\ell_1-\ell_2|/2<\theta<(\ell_1+\ell_2)/2\). This range contains
\((\delta,L)\) for every pair of extracted lengths. Hence
\(K*K-(1+\varepsilon)^{-2}\kappa_{\rm flat}\) is nonnegative
and decreasing on the centered half-period. All pair and
self deficits from this remainder are nonnegative by
rearrangement.

Repeat the self estimate for \(\kappa_{\rm flat}\) integrating
only \(a\in[\delta,L/1200]\), which retains at least half
of (TWA4). The consecutive cross estimate loses at most
\(2L(\delta/L)^2\) under this flattening. Indeed for the
flattened kernel the reflection and rotation reductions
still apply. The label-3 shift is at most \(L\). For the two
moving labels the centered and rotated overlaps at displacement
zero both equal the smaller width. At each angular displacement
\(|\theta|\le\delta\), both such overlaps decrease from the
smaller width by at most \(|\theta|\), so their difference
has magnitude at most \(|\theta|\). The raw total overlap
difference where the bump is removed is therefore at most
\(L+2\delta\le2L\). The removed central bump has mass
\((\delta/L)^2\).
Consequently the same rounding still leaves cross gap greater
than \(L/25\). Use positivity of the actual convolution square
\(K*K\) to allocate the self costs within the two types, and
use the flattened kernel through the rearrangement remainder
only. This proves
\[
 \mathbb E_{R,S}A_{K*K}(F_R,F_S)
 \ \ge\ \frac{(1+\varepsilon)^{-2} L}{48\cdot1200^3}
       \min\{\lambda^2,(1-\lambda)^2,2\lambda(1-\lambda)\}.      \tag{TWA5}
\]
The square of the group-and-extraction mass multiplies (TWA5)
before integrating over the latent radius. This is a true
finite-correlation comparison on the chosen radial branch.
It requires exact two-type widths on the selected receiving
group, and it does not estimate the aligned excess there.
