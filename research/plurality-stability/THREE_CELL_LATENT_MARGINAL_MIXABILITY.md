# A marginal-law obstruction for latent angular scores

A common-latent angular comparison can retain the complete marginal
score distributions and the pointwise three-label simplex constraint
while discarding where the scores originate on the circle. For a finite
amplitude opposite-transfer profile the resulting relaxation can attain
the independently aligned objective exactly. This also happens for
short clipped kernels from the actual Gaussian latent construction.
For a common blur the same obstruction retains the sharp scalar
first-derivative bound on each coordinate of the blurred scores.

## The marginal relaxation

Use angles in turns and let \(R\) have an arbitrary probability law
\(\lambda\). Write \(b=1/3\) and
\[
 p(R)=(b+x(R),b-x(R),b).
\]
Fix a clipping width \(h>0\) and assume
\(2h\le p_i(R)\le1-2h\) for each label and almost every \(R\).
Let \(k_R\) be even probability densities supported on \([-h,h]\),
nonincreasing as functions of circular distance to zero. Write \(K_R\)
for their distribution functions on the real line. The independently
aligned scalar score functions are
\[
 V_i(\theta)=\mathbb E_R[(k_R*1_{I_{p_i(R)}})(\theta)],
\]
where \(I_p\) is the centered arc of width \(p\). For any actual
colorings at the receiving radii, define the averaged scores
\(U_i(\theta)=\mathbb E_R[(k_R*1_{A_i(R)})(\theta)]\).
They form a simplex-valued function on the circle. Circular
rearrangement also gives the weak majorization inequalities
\[
 \int_E U_i\le \int_{I_{|E|}}V_i,\qquad
 \int U_i=\int V_i,\qquad \text{every measurable }E.
\]
Use the rearrangement inequality at each radius and average.
Equivalently, the laws of \(U_i\) under uniform angle are dominated
in convex order by those of \(V_i\). A natural relaxation of the
angular agreement \(\sum_i\int U_i^2\) uses only these three individual
law constraints and the pointwise simplex constraint. This is a joint
mixability problem when the three scalar bounds are saturated.
[Circle convolution rearrangement, Christ–Iliopoulou Theorem 1.1](https://arxiv.org/abs/1808.08368)
· [Wang and Wang, Joint Mixability, Definition 2.1](https://doi.org/10.1287/moor.2015.0755)

Write \(\nu_i\) for the law of \(V_i\) restricted to \((0,1)\)
and \(\mathcal R(s)=1-s\) for reflection of a score. On the right
semicircle, let \(t=b/2-\theta\). The three scores are
\[
 H(t)=\mathbb E K_R(t+x(R)/2),\qquad 1-H(-t),\qquad
 K_3(t)=\mathbb E K_R(t).
\]
Indeed each convolved arc sees only its near endpoint on that
semicircle. The width restrictions ensure that wrapping near the
antipodal cut cannot meet the arc and the left endpoint never
interferes. They also ensure that all transitions are contained
in the image of the right semicircle, since the functions are
identically zero or one outside that image. By evenness of the
scores on the full circle, each of the transition measures is
twice the corresponding real-line pushforward of Lebesgue measure
restricted to interior scores. In particular
\(\nu_2=\mathcal R_\#\nu_1\) and \(\nu_3=\mathcal R_\#\nu_3\).

## Exact saturation

Suppose
\[
                         \nu_1\ge \nu_3/2 .                    \tag{AMX1}
\]
Assign the following three finite measures along the edges of the
simplex, with parameter \(s\in(0,1)\):
\[
 \begin{array}{c|c}
 \text{vector}&\text{measure}\\ \hline
 (s,0,1-s)&\nu_3/2\\
 (0,s,1-s)&\nu_3/2\\
 (s,1-s,0)&\nu_1-\nu_3/2 .
 \end{array}
\]
Put the remaining specified atoms at the pure vertices, assigning
mass \(\Pr(V_i=1)\) to the vertex of label \(i\). Each coordinate now
has the prescribed law on \((0,1]\), by the two reflection identities.
The whole measure has mass one because all its vectors have sum one
and the sum of the three coordinate first moments is
\(\sum_i\int V_i=1\). This also fixes the masses at zero in each
coordinate. Thus these three marginal distributions are attained
exactly by a simplex-valued random vector. Realize the measure on
a circle with uniform angular measure, which is an atomless
probability space.

It follows that \(\sum_i\int V_i^2\) is the precise optimum of
the stated marginal-law relaxation. There is no positive penalty
in this relaxation even for nonconstant \(x\) of finite amplitude.
For example \(x=\pm1/10\) with equal probability is balanced and
has \(\mathbb E|p(R)-p(R^{\prime})|^2=1/25\) for an independent
draw \(R^{\prime}\). The transition argument applies at any \(h\) and
blur meeting (AMX1) and the displayed width constraints.
The relaxation only retains the averaged score laws in a single
latent block. It does not impose that the score fields are angular
convolutions of one ordinary assignment or retain jointly the
averages of several different radial blocks.

## A sufficient blur condition

Assume a symmetric log-concave reference density \(k_*\) positive
on \((-h,h)\), supported on \([-h,h]\), with CDF \(K_*\).
Suppose \(M\ge1\) and
\[
                  M^{-1}k_*\le k_R\le M k_*\quad
                      \text{almost everywhere for almost every }R.
\]
Let \(J_*(s)=k_*(K_*^{-1}(s))\) for \(0<s<1\). It is concave,
nondecreasing up to \(1/2\), and symmetric about \(1/2\).
Indeed its derivative where defined is
\((\log k_*)^{\prime}(K_*^{-1}(s))\), which is nonincreasing by
log-concavity. Set \(J_*(0)=J_*(1)=0\), which preserves concavity
even if the interior limits at the endpoints are positive.

Write \(J_R(s)=k_R(K_R^{-1}(s))\). For \(s\le1/2\), at
\(t=K_R^{-1}(s)\le0\) one has \(s/M\le K_*(t)\le Ms\).
Nondecrease and concavity give
\(M^{-1}J_*(s)\le J_*(K_*(t))\le M J_*(s)\).
The same holds by reflection at \(s\ge1/2\). The density ratio then
gives \(M^{-2}J_*\le J_R\le M^2 J_*\).
The same comparison holds for the density averaging the \(k_R\)
without shifts, by the original pointwise density ratio.

At almost every \(t\), Jensen gives
\[
 H^{\prime}(t)
 \le M^2\mathbb E J_*(K_R(t+x(R)/2))
 \le M^2 J_*(H(t)).
\]
Differentiate under the expectation using boundedness of the
densities. At outside-support arguments the derivative vanishes,
consistent with the assigned endpoint values of \(J_*\).
On the inverse image of any compact interior score interval,
\(K_*^{-1}\circ H\) is therefore \(M^2\)-Lipschitz. This proves
\(\nu_1\ge M^{-2}\nu_*\), where \(\nu_*(ds)=2\,ds/J_*(s)\) on
\((0,1)\). More explicitly, for a Borel set \(E\) of interior
scores the map sends \(H^{-1}(E)\) onto \(K_*^{-1}(E)\), and a
Lipschitz map can increase Lebesgue measure by at most its
Lipschitz constant. This argument allows plateaus of \(H\).
For \(K_3\) the density-at-quantile lower bound instead gives
\(\nu_3\le M^2\nu_*\). Combining proves
\[
                           \nu_1\ge M^{-4}\nu_3.                 \tag{AMX2}
\]
Thus (AMX1) holds whenever \(M^4\le2\). A common symmetric
log-concave kernel takes \(M=1\).

For the actual Gaussian latent short scores, choose at a fixed
latent radius a common half-width \(h\le1/4\). Restrict receiving
radii to any group and normalize the short kernel at each radius
by its own mass. It has density proportional on \([-h,h]\) to
\[
       e^{a_R(\cos(2\pi t)-\cos(2\pi h))}-1,\qquad
       a_R=\frac{\sqrt\rho\,sR}{1-\rho}.
\]
The averaged receiving radius law includes the short masses.
Use \(k_*\) proportional to \(\cos(2\pi t)-\cos(2\pi h)\) on
\([-h,h]\). This is log-concave because it is nonnegative
and concave there. Set \(\delta=\sup_R a_R(1-\cos(2\pi h))\)
on the selected group. Factoring \(a_R(\cos(2\pi t)-\cos(2\pi h))\)
shows the required density ratio with
\[
 M=\frac{e^\delta-1}{\delta}\le e^{\delta/2+\delta^2/24}.
\]
The last bound follows from
\((e^\delta-1)/\delta=e^{\delta/2}\sinh(\delta/2)/(\delta/2)\)
and the power-series inequality \((2n+1)!\ge6^n n!\).
The ratio at \(\delta=0\) is interpreted by continuity.
For \(\delta\le1/3\), \(M^4<2\), since
\(2/3+1/54<56/81\le\log 2\).
This gives exact saturation for the stated short part of a
true latent Gaussian angular kernel, with \(a_R\) varying.
It holds locally at every latent radius and receiving group
meeting those conditions. [Gaussian latent clipping (LT1)](THREE_CELL_LATENT_TRIPLE_ANGULAR.md#lt1-exact-common-latent-bound)

## Retaining the scalar angular slope

In the common-blur case, also assume \(k=k_*\) is absolutely
continuous with value zero at its support endpoints. An actual
averaged score \(U_i\) necessarily satisfies
\[
             |U_i^{\prime}(\theta)|\le J_*(U_i(\theta))
                 \quad\text{almost everywhere}.               \tag{AMX3}
\]
Indeed its derivative is an integral of \(k^{\prime}/k\)
against a function with values in \([0,1]\) of \(k\)-weighted
mass \(U_i(\theta)\). The ratio is nonincreasing by log-concavity,
so that integral is at most the integral over the leftmost
interval of the specified \(k\)-mass. This equals
\(k(K_*^{-1}(U_i(\theta)))\) because the kernel vanishes at the
left endpoint. The absolute bound follows by symmetry for the
minimum. One may average the original indicators before this
calculation because the blur is common.

Even (AMX3) allows exact saturation of the marginal relaxation.
Indeed \(\nu_3=\nu_*\) and \(\nu_1\ge\nu_*\). Each of the
three edge measures in (AMX1) dominates the measure \(ds/J_*(s)\).
Parametrize the circle as a cycle through the three pure vertices,
with the dwell lengths \(\Pr(V_i=1)\). Between consecutive
vertices traverse the matching edge by the quantile of its edge
measure, traversing in the direction joining the vertices.
Domination by \(ds/J_*(s)\) makes this edge traversal continuous
and Lipschitz. More precisely, the time to traverse scores
\(s_1\) to \(s_2>s_1\) is at least
\(\int_{s_1}^{s_2}ds/J_*(s)=K_*^{-1}(s_2)-K_*^{-1}(s_1)\).
This yields (AMX3), also for the complementary coordinate
because \(J_*(1-s)=J_*(s)\). Atoms of an edge measure correspond
to stops along the edge and are allowed. Each coordinate has
total variation two, from its two monotone transitions.
Thus retaining the full three score marginals, pointwise
categorical balance of the scores and their exact scalar
first-derivative bound still does not yield a positive radial
variation penalty for this short common blur.
