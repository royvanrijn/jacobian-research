# Conditional affine witnesses and the area of three posterior scores

Fix \(0<r<1\), put \(s=\sqrt r\), \(\sigma=\sqrt{1-r}\) and
let \(T\) be a centered regular tripod. The derivatives below keep the
partition fixed. For an ordinary planar three-cell partition \(A\)
assume all masses positive, finite Gaussian perimeter and
\(H_e=T_s\nu_e\in L^2(\gamma_2)\) for its three Gaussian pair
arclengths \(\nu_e\). This includes actual balanced maximizers by
[JT4](THREE_CELL_COUPLED_TRANSLATION_TEST.md#a-lower-bound-using-unoriented-interface-measures).
Write
\[
 p=T_s1_A,\qquad M=s^{-1}Dp,\qquad
 X=\sum_e\int H_e^2\,d\gamma_2,\qquad
 J=\frac1r\int|\det Dp|\,d\gamma_2.
\]
Use orthonormal coordinates on the centered label plane
\(\Lambda=\mathbf1^\perp\) for the derivatives, and their translated
coordinates on \(\sum p_i=1\) for area. In particular area in
\((p_1,p_2)\) coordinates gets a factor \(\sqrt3\).

For each observation \(x\) consider the partition of the standard
Gaussian \(z\)-plane with labels \(A(sx+\sigma z)\). Let \(P_x\) be
its Gaussian perimeter, counting each interface once, \(I_x\) the
minimum perimeter for its masses \(p(x)\), and \(\tau_e(x)\) the
largest matched mass on the two cells of tag \(e\) in this plane.
The matching requires two dominated submeasures of equal mass and
equal first moment. With \(f=\phi(0)\), set
\[
 w_x=\frac1{2f}\max\left\{\max_e \tau_e(x)^2,\,
                               \tfrac12\sum_e\tau_e(x)^2\right\},
 \qquad
 B=\frac1{\sigma^2}\int\left[P_x^2-(I_x-w_x)^2\right]\,d\gamma_2(x).
\]

## CWA1. A lower bound with the exact tripod cross term

Let \(\Delta=S'_r(A)-\mathcal E_r(A)\), where
\(\mathcal E_r=2X+\sum_{e<g}\int H_e H_g\,d\gamma_2\) is the
unoriented interaction of JT4. Then \(0\le w_x\le I_x\le P_x\),
\(B\ge0\), and
\[
 S'_r(A)\ \ge\ 2X+\tfrac23 J+\tfrac23 B+\tfrac43\Delta .
 \tag{CWA1}
\]
The Jacobian term recovers exactly the missing cross interaction at
\(T\), where \(S'_r(T)=2X_T+2J_T/3\), \(B_T=\Delta_T=0\).
The sign \(\Delta\ge0\) is used only for actual maximizers. For a
nonsimplex such maximizer at \(r\ge .9335\) satisfying the right
contact inequality \(S'_r(A)\le S'_r(T)\), we must therefore have
\[
 3(X_T-X)+(J_T-J)\ \ge\ B+2\Delta
       \ \ge\ B+\frac{1-r}{900\sqrt{1-r^2}}\sum_e\tau_e^2 ,
 \tag{CWA2}
\]
where the last masses are for the **original** Gaussian partition
by [MW1a](THREE_CELL_ADAPTIVE_WITNESS_TESTS.md). Alternatively the
term \(2\Delta\) pays for the entire right side of MW1 multiplied
by \(2/(2-r)\), retaining a metric gain as well. In fact \(B>0\) for
every nonsimplex balanced \(A\) under the stated finiteness hypotheses.
The conditional term and the original witness term can be charged
simultaneously.

### Conditional assignment

The conditional Gaussian density in the original coordinates is
\(M_s(x,y)d\gamma_2(y)\) with \(M_s\) the relative Mehler kernel.
Rescaling arclength gives \(P_x=\sigma\sum_e H_e(x)\).
Differentiating the conditional Gaussian integral shows that the
matrix \(C\) of cell first moments in the \(z\)-plane is
\(\sigma M(x)\). Write \(\|C\|_*\) for the sum of its two singular
values. Among centered equilateral linear scores \(g_i\cdot z\) with
pair distances one, the largest integral on the actual labels is
\(\|C\|_*/\sqrt2\). Indeed their row matrices are precisely the
isometries onto \(\Lambda\) divided by \(\sqrt2\), and the claim
follows by singular value decomposition.

Choose a maximizing frame and add constants to its scores to give
affine functions \(\ell_i\) whose winner has masses \(p(x)\).
For example minimize the expected maximum minus the mass-weighted
sum of added constants on \(\Lambda\). This is coercive since all
masses are positive, and affine ties are null, so the first
derivatives impose those masses. The model winner is a translated
regular tripod. By Gaussian divergence its linear assignment integral
is its perimeter, since the incident gradient differences are unit
normals. This equals \(I_x\) by
[Milman–Neeman, Theorems 1.1–1.2](https://arxiv.org/pdf/1805.10961v3)
applied with three positive masses in dimension two. The added
constants cancel by equality of the masses. Consequently the integral
of the pointwise regret \(\max_i\ell_i-\ell_{A(sx+\sigma z)}\)
is \(I_x-\|C\|_*/\sqrt2\).

On matched submeasures for pair \(ij\) the regret integral is at
least half the absolute moment of \(\ell_i-\ell_j\) on their sum,
by first-moment and mass matching. The projection of this sum has
density at most \(f\) since the two cells are disjoint and the
gradient difference is unit. Filling the interval nearest zero
therefore gives at least \(\tau_{ij}(x)^2/(2f)\) for this regret
bound, as in [AW6](THREE_CELL_AFFINE_WITNESS_COST.md#the-ordinary-normal-error-controls-all-three-matched-masses).
When we sum the three bounds each source is used at most twice.
Taking the better of the two estimates proves
\[
       \sigma\|M(x)\|_*/\sqrt2\le I_x-w_x\le P_x.              \tag{CWA3}
\]

For measurability, twice the matched mass equals the infimum of
\(\int_i(1-\ell)_+\,d\gamma_2+\int_j(1+\ell)_+\,d\gamma_2\)
over affine \(\ell\) in conditional coordinates, even with unequal
masses. Indeed the attainable vectors of signed mass and first-moment
differences together with total selected mass form a compact convex
set by weak-star compactness of the two density intervals in
\(L^\infty\). Its highest point on the zero-difference axis has
height \(2\tau_{ij}(x)\). Strictly separating any higher point on
that axis gives a positive coefficient on height. Normalize it to
one and maximize the resulting linear functional by pointwise
selection, obtaining the displayed bound below the proposed higher
height. The reverse bound follows by testing matched measures.
Rational coefficients suffice by continuity, proving measurability.
All quantities in \(B\) are now integrable by the \(H_e\) hypothesis.
If \(A\) is balanced and off the simplex orbit, no conditional
partition is a translated regular tripod. Otherwise undoing the
change of variables would give such a tripod for \(A\), centered by
balance and uniqueness of the model prices
[PF1](GAUSSIAN_SCORE_SUPPORT_FLOW.md#a-graph-formula-for-the-functional-perimeter-inequality).
Hence \(P_x>I_x\) by the uniqueness theorem, proving strictness of \(B\).

### The planar matrix identity

Put \(Y=\sum_{e<g}\int H_e H_g\,d\gamma_2\).
Hermite differentiation gives \(S'_r(A)=\int\|M\|_F^2\,d\gamma_2\)
as in [NS1](THREE_CELL_ADAPTIVE_NORMAL_SATURATION.md#normal-saturation-and-the-scalar-interface-form).
For two singular values,
\(\|M\|_*^2=\|M\|_F^2+2|\det M|\). Thus
\[
 \frac2{\sigma^2}\int
   \left[P_x^2-\tfrac12\sigma^2\|M\|_*^2\right]d\gamma_2
   =2X+4Y-S'_r(A)-2J=3Y-\Delta-2J .
\]
The left side is at least \(2B\) by (CWA3). Eliminate \(Y\)
using \(S'_r(A)=2X+Y+\Delta\) to obtain (CWA1).
For \(T\) each conditional assignment is a translated tripod so its
own frame attains the upper support in (CWA3), and all matched
masses vanish. Its constant normal directions give \(\Delta_T=0\)
by the boundary derivative identity. This proves the claimed equality.

## CWA4. Counting covered areas at the smoothing scale

For \(R>0\), let \(d_R(u)\) be the winding number of
\(p(\partial B_R)\) about \(u\), defined off the image curve. Then
\[
 J\ge \frac1{2\pi r}\int_0^\infty R e^{-R^2/2}
                      \int |d_R(u)|\,du\,dR .                  \tag{CWA4}
\]
One may replace the absolute winding number by the sum of its
counterparts on any finite collection of disjoint open disks in
\(B_R\), provided the integrated bound is measurable in \(R\).
For example if \(m\) such disks each wind nontrivially about
every point with \(u_i>\eta\) for all \(i\), \(0\le\eta<1/3\),
their contribution alone gives
\(J\ge m e^{-R^2/2}\sqrt3(1-3\eta)^2/(4\pi r)\) at this single
radius.

Indeed at a regular value off the boundary the signed count of
preimages in the disk equals the winding number. This follows by
integrating the angular differential about \(u\) after deleting
small circles about the preimages, on each of which the local
degree is the sign of the determinant. The unsigned count dominates
the stated absolute degrees. The image of each smooth boundary
has area zero. On the regular set one can partition into countably
many measurable pieces inside inverse charts. Change of variables
on those pieces and Sard's theorem give the integral of the unsigned
count as \(\int_{B_R}|\det Dp|\,dx\). Integrate in \(R\) using
\(e^{-|x|^2/2}=\int_{|x|}^\infty R e^{-R^2/2}\,dR\).
For the single-radius bound use the minimum density on that disk
and the area \(\sqrt3(1-3\eta)^2/2\) of the inner triangle.
The same area argument for a different score map appears in
[RR13–RR15](THREE_CELL_RANK_ROUNDING.md#the-score-area-and-its-multiplicity).

There is equality in (CWA4) for \(T\). Indeed its posterior map
\(p_T\) is a diffeomorphism onto the open probability triangle by
the model price map of PF1, with prices linear in the observation
and invertible on the plane. More generally, fix a vector \(a\)
and assume
\[
 \left|p_T^{-1}(p(x))-(x-a)\right|\le b(R)
                    \quad (|x|=R)
\]
for a measurable \(b(R)\ge0\). Then the inner integral in (CWA4)
is at least the area of \(p_T(B_{(R-b(R))_+}(-a))\). In fact the
straight-line homotopy in inverse coordinates avoids every point
of that smaller disk, and composing with \(p_T\) preserves the
absolute degree. This gives a test on the actual scores at
\(\sqrt r\), without tracing interfaces from a junction.

## CWA5. A quadratic cost for a common displacement

Suppose the last inverse-coordinate bound holds with constant
\(b\ge0\) on \(0<R\le L\), allowing \(L=\infty\). Then
\[
 J\ge J_T\exp\!\left[-\frac{|a|^2+b^2}2
                    -b\sqrt{|a|^2+2(1-r)}\right]
                     -\frac{\sqrt3}{4\pi r}e^{-L^2/2}.          \tag{CWA5}
\]
Thus a uniform error of size \(b\) about a translated profile
costs at most order \(b\sqrt{1-r}+b^2+|a|^2\) in relative area,
apart from the displayed truncation error.

Indeed let \(\mu\) be the probability measure with density
\(|\det Dp_T(y)|e^{-|y|^2/2}/(2\pi r J_T)\). Integrating the
preceding disk bound in \(R\) gives
\[
 J\ge\frac1{2\pi r}\int |\det Dp_T(y)|
       \left(e^{-(|y+a|+b)^2/2}-e^{-L^2/2}\right)_+\,dy .
\]
Drop the positive part. The total unweighted area is
\(\sqrt3/2\) by the diffeomorphism. The first term divided by
\(J_T\) is the \(\mu\)-expectation of
\(\exp[-y\cdot a-(|a|^2+b^2)/2-b|y+a|]\). By rotational symmetry
of order three the mean of \(y\) vanishes. Jensen and
Cauchy–Schwarz give (CWA5) once we show
\(\mathbb E_\mu |y|^2\le2(1-r)\).

At \(T\), identify physical and label planes so that
\(M=\sqrt2\sum_e H_e q_e q_e^\top\), with
\(q_{ij}=(e_i-e_j)/\sqrt2\), by the derivative formula in NS1.
Each pair of distinct unit directions has squared determinant
\(3/4\). Thus \(|\det Dp_T|=(3r/2)\sum_{e<g} H_eH_g\), here
using the model \(H_e\). In the measure \(H_eH_g\,d\gamma_2(y)\),
introduce the two ray positions \(u,v\) from the Mehler integrals.
Conditionally on them, completing the Gaussian square gives \(y\)
mean \(s(u+v)/(1+r)\) and covariance \(\sigma^2 I/(1+r)\).
Their marginal is the joint Gaussian density of correlation \(r\)
restricted to the two rays. For the lengths \(l,m\) it is
proportional to
\(\exp[-(l^2+m^2+rlm)/(2(1-r^2))]\) on the positive quadrant.
Scaling both variables, or integrating first in the radial variable,
gives \(\mathbb E(l^2+m^2+rlm)=2(1-r^2)\).
Since \(|u+v|^2=l^2+m^2-lm\), this proves
\[
 \mathbb E_\mu|y|^2\le
 \frac{2(1-r)}{1+r}+\frac{2r(1-r^2)}{(1+r)^2}=2(1-r).
\]

These estimates give no general lower bound on \(3X+J+B\) by
\(3X_T+J_T\). In particular winding at the adjusted winning
scale \(r\) does not by itself supply the area at \(\sqrt r\).
Excluding (CWA2) at an unrestricted right contact remains open.
