# An explicit near-one interval for three-cell plurality

For every \(d\ge2\) and every correlation
\[
           1-\tfrac12\,10^{-750000}\le\rho<1,              \tag{NT1}
\]
the regular three-cell simplex maximizes Gaussian noise stability
among ordinary balanced partitions of \(\mathbb R^d\), uniquely
up to rotation, label permutation and null sets. The corresponding
balanced low-influence three-candidate plurality inequality holds
throughout the same interval. The estimate uses the polynomial binary collar, followed by
quantitative annular fitting and the bounded comparison.

## Cutoff and order of choices

Write \(e=\sqrt{2(1-\rho)}\) and define
\[
 \begin{split}
 S_{\rm ch}&=10^{2200}, & b&=10^6S_{\rm ch},\\
 m_*&=10^{-120},& h&=\frac{m_*}{10^5(1+b)^2}, &
 \Lambda&=10^{-2281},\\
 \alpha&=10^{-8}\Lambda,& \xi&=10^{-14}\alpha^2, &
 S_{\rm a}&=10^{90}\xi^{-5},\\
 \theta&=10^{-30}\Lambda^3,&
 U&=10^{650}\bigl(100(4S_{\rm a}+1)\bigr)^4(2\theta)^{-4},
 & R_{\rm a}&=10^{123000}.
 \end{split}                                               \tag{NT2}
\]
Here (NT1) gives \(e\le10^{-375000}\).
As \(1+b\le10b\), one has \(h\ge10^{-4539}\) and
\(\Lambda\le\sqrt h/10^{11}\).
Moreover \(S_{\rm a}=10^{23050}\) and
\[
              U\le10^{1742}\Lambda^{-52}=10^{120354}.
\]
This follows from \(100(4S_{\rm a}+1)\le10^3S_{\rm a}\)
and \(2\theta\ge10^{-30}\Lambda^3\).
The radius \(R_{\rm a}\) is for the microscopic launch annulus.
The final Gaussian comparison uses physical cutoff radius 9.

Consider an actual balanced planar maximizer at such a noise
length. The coarse bound (UR6) with \(p=4000\) gives a centered
simplex \(T\) with Gaussian mismatch at most \(10^{-4000}\).
The inequality \(375000>71\cdot4000+570\)
gives the coarse input, and \(e\le S_{\rm ch}^{-10}\)
gives the noise restriction for the chart transfer.
Using this alignment, the bounded-chart construction gives an
actual triple near zero by its fixed-circle winding test.
Denote its physical position by \(p_0\).
The chart will need a microscopic tripod fit of absolute area
error \(m_*\) on the radius-\(b\) noise ball centered at \(p_0\).
[Coarse power bound (UR6)](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md#explicit-input-and-example-for-gaussian-maximizers)
· [Bounded-chart target and actual triple](THREE_CELL_NEAR_ONE_NUMERIC_BOUNDED_CHART.md)

## Central fit and exact comparison

The constants (NT2) are chosen before taking \(e\) small.
Apply the explicit launch collar theorem (CB3)–(CB4) at \(p_0\),
with \(\Lambda,\alpha,\xi,S_{\rm a},U,R_{\rm a}\).
Its radius and noise conditions hold. In particular
\(R_{\rm a}\ge10^6U\), \(e\le(10^{16}U)^{-1}\),
\(\ell_*=10^{-55}\xi^2=10^{-9239}\), and
\[
 eR_{\rm a}\le10^{-252000}<\ell_*/2,\qquad
 eR_{\rm a}^2\le10^{-129000}<10^{-35}\Lambda.
\]
Thus the three annular binary graphs exist with actual slopes
at most \(\Lambda\) in the launch axes. Their one-sided
winner-set bounds and launch apex error are stronger than
those required in (NC1), since \(5R_{\rm a}+1<8R_{\rm a}\)
and \(\alpha<10^{-6}\).

Next (NC1)–(NC3) give a regular annular tripod with strip
half-width at most \(h\). For (NC2), the slope condition follows
from the definition of \(\Lambda\) and the lower bound on \(h\).
Also \(R_{\rm a}\ge10^{17}/h\) and
\(eR_{\rm a}^2\le10^{-129000}<h^2/10^{30}\).
The annular tripod apex \(v\) is within \(R_{\rm a}/8\) noise
units of the actual triple. Its physical position is still
in \(B_2\). The unweighted annular defect between radii
\(R_{\rm a}/2\) and \(3R_{\rm a}\), centered at \(v\), lies
in the three strips specified in (AG4).
[Explicit launch collars and annular fit](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md#explicit-annular-graph-collars)

Apply (AG19) at the physical center corresponding to \(v\), with
\(M=2,\ R=R_{\rm a}\). The radius-\(b\) disk about the original
triple lies in \(B_R(v)\) because \(R\ge8b\).
The radius condition follows from \(R\ge10^{17}/h\), which
in particular implies \(R^3\ge 10^4/h=10^9(1+b)^2/m_*\).
For the noise condition, use \((1+R)^3\le8R^3\) and
\[
 eR^3\le10^{-6000}<h/(24\cdot10^{25}).
\]
It follows that
\(e\le m_* / [10^{30}(1+M)(1+R)^3(1+b)^2]\).
The central comparison therefore gives the required area error
less than \(m_*\), for a tripod of free translation.
[Uniform-repair central fit (AG17)–(AG19)](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md#central-fitting-using-the-uniform-volume-directions)

The numerical bounded-chart transfer now gives the unique actual
triple on the comparison region and all the local graph and
rotation-gauge inputs of (R17). The independent exterior
confinement supplies the exterior tube condition, with angular
margin for the gauge rotation. The noise length here is also
below \(10^{-18}\). With \(R=9\), (R17) gives
\(N_\rho(A)-N_\rho(T)\ge (E_C+E_O)/512\).
Maximality forces both energies to vanish. The vanishing
criterion in the exact comparison gives \(A=T\) almost everywhere
in the selected gauge, including the annular cutoff where at
least one cutoff is positive. This finishes the planar proof.
[Numerical bounded chart](THREE_CELL_NEAR_ONE_NUMERIC_BOUNDED_CHART.md#chart-and-gauge-budget)
· [Exterior confinement](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Relative comparison (R17)](THREE_CELL_NEAR_ONE_WIDE_CHART.md)
· [Equality in the core and exterior energies](THREE_CELL_NEAR_ONE_EXACT.md#exact-comparison-and-equality)

## Ambient dimension and the voting consequence

Existence and dimension reduction follow from Heilman–Tarter,
Lemma 2.3 and Theorem 1.9, with three positive prescribed masses
at positive correlation. Every optimizer is cylindrical over a
planar optimizer after rotation and null changes. Its planar
partition is balanced and satisfies the previous proof. This gives
the stated Gaussian optimum and equality throughout (NT1).
[Heilman–Tarter](https://arxiv.org/abs/2011.05583)

For any fixed \(\rho\) in (NT1) and any \(\epsilon>0\), there
are \(D\) and \(\tau>0\) such that every balanced
\(f:[3]^m\to\Delta_3\) under the uniform product measure with every
degree-\(D\) influence at most \(\tau\) has
\[
   \mathbb E\langle f(X),f(Y)\rangle
       \le \lim_{n\to\infty}\mathsf S_\rho(\operatorname{Plur}_{3,n})
                      +\epsilon .
\]
The product noise retains each vote with probability \(\rho\)
and resamples it uniformly otherwise. Isaksson–Mossel,
Theorem 7.1, gives an ordinary Gaussian partition of the same
masses whose stability differs by at most \(\epsilon\).
Apply (NT1) and their Lemma 7.3, which identifies the plurality
limit with the regular simplex stability. The condition on
ordinary influences implies the stated degree-\(D\) condition.
[Isaksson–Mossel](https://arxiv.org/pdf/0903.3362)

The loss from the binary collar is now polynomial in the observation
radius and inverse slope tolerance. The force estimates in the bounded chart use the local Gaussian
density, so they do not carry a minimum-density loss over the
whole bounded region. The interval is still very small because
of the mesoscopic fit tolerances and the large launch support. The middle range from the lower
certificate to the near-one interval remains open.
[Exact scalar margins](check_three_cell_numeric_near_one.py)
