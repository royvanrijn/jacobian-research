# Radial agreement and consecutive arcs at the Gaussian noise scale

Let \(\rho_j\uparrow1\) and \(\varepsilon_j=\sqrt{2(1-\rho_j)}\).
Let \(A^{(j)}\) be balanced planar three-cell partitions whose
noise disagreements satisfy
\[
  1-S_{\rho_j}(A^{(j)})\le 1-S_{\rho_j}(T)+o(\varepsilon_j),
\]
where \(T\) is the regular simplex. On each circle write
\(F_R=(1_{A_i(R)})_i\) for the angular coloring and
\(p_R=\int F_R\,d\sigma\) for its widths. The sequence index is
omitted in these quantities. Let \(P_\rho\) denote the joint
law of the two radii of a correlated planar Gaussian pair,
and \(\nu\) their common marginal.

The discrepancy on a common angular coordinate satisfies
\[
   \frac1{\varepsilon_j}
   \iint\|F_R-F_S\|_{L^1(\sigma;\ell^1)}\,dP_{\rho_j}(R,S)
                       \longrightarrow 0 .                 \tag{NC1}
\]
On every compact annulus \(I\subset(0,\infty)\), let \(d_R\)
be the smallest \(L^1(\sigma;\ell^1)\) distance from \(F_R\)
to a partition into consecutive arcs of the same three widths.
Then
\[
   \int_I \min\{1,(d_R/\varepsilon_j)^4\}\,d\nu(R)
                       \longrightarrow 0 .                 \tag{NC2}
\]
Thus consecutive arcs approximate the actual angular coloring
to accuracy \(o(\varepsilon_j)\) in radial probability on each
fixed annulus. This applies to actual maximizers and to
asymptotically perimeter-optimal competitors, with no angular
graph or radial Lipschitz hypothesis. The criterion is
invariant under rotation and relabeling.

## The directional energy controls radial agreement

Use angular coordinates in \(\mathbb R/\mathbb Z\), with one
period equal to one revolution. For two fixed radii define
\[
 D_{R,S}(t)=\|F_R-\tau_t F_S\|_{L^1(\sigma;\ell^1)} .
\]
Translation invariance of the circle norm and the triangle
inequality give
\[
 \begin{split}
 D_{R,S}(0)&\le D_{R,S}(t)
                      +\|\tau_t F_S-F_S\|_1\\
           &\le D_{R,S}(t)+D_{R,S}(t/2)+D_{R,S}(-t/2).
 \end{split}
\]
In the second line compare the two translates of \(F_S\)
at \(t/2\) and \(-t/2\) through \(F_R\).
For \(0<\ell\le1/4\), averaging in \(t\) yields
\[
        D_{R,S}(0)\le \frac{5}{2\ell}
                           \int_{-\ell}^{\ell}D_{R,S}(t)\,dt. \tag{NC3}
\]
Given \(R,S\), the absolute angle is uniform and the relative
angle has density
\(k_\kappa(t)=e^{\kappa\cos(2\pi t)}/I_0(\kappa)\), where
\(\kappa=\rho RS/(1-\rho^2)\).
For \(\kappa\ge1\),
\[
 I_0(\kappa)\le e^\kappa\sqrt{\pi/(8\kappa)}.
\]
Indeed \(1-\cos(2\pi t)\ge8t^2\) on the centered period.
For \(\ell=\min(1/4,(2\pi\sqrt\kappa)^{-1})\) it follows that
\(\ell\inf_{[-\ell,\ell]}k_\kappa\) has an absolute positive
lower bound. For \(\kappa<1\) use \(k_\kappa\ge e^{-2}\) and
\(\ell\ge1/(2\pi)\). Consequently \(D_{R,S}(0)\) is bounded
by an absolute constant times the full conditional angular
disagreement. This estimate holds for every positive rate.

The compactness and sharp directional-energy argument
(P2–P4) applies under the stated upper bound on the disagreement.
Along any subsequence, pass to a further subsequence and align
the partitions so that they converge in Gaussian label
measure to \(T\). The rescaled positive measures in the
midpoint and displacement variables
\[
 w=(X+Y)/2,\qquad z=(X-Y)/\varepsilon_j
\]
converge jointly to the measure
\[
 d\Lambda(w,z)=\phi_2(w)
                     \sum_i |z\cdot n_i(w)|\,d|D1_{T_i}|(w)\,d\gamma_2(z).
\]
Here \(\gamma_2\) is the standard Gaussian law of the
displacement and \(D1_{T_i}\) the distributional interface
measure. The total masses also converge. In these coordinates
the measure before taking the limit is the law of \((w,z)\)
weighted by \(\|1_A(X)-1_A(Y)\|_{\ell^1}/\varepsilon_j\).
Equality of limiting total mass uses the perimeter minimum and
the upper bound in the hypothesis. On a simplex ray,
\(n_i(w)=\pm e_\theta(w)\), the angular unit vector.
[Joint directional measure convergence (P2–P4)](THREE_CELL_NEAR_ONE.md#compactness-and-the-sharp-perimeter-lower-bound)

Fix \(I=[m,M]\) with \(0<m<M\), and fix \(0<\delta<1\).
In (NC3) use
\(\ell=m\delta\varepsilon_j/(4\pi M^2)\).
On \(I^2\) the parameter \(\kappa\) is comparable to
\(\varepsilon_j^{-2}\). The bound on \(I_0\) and
\(1-\cos(2\pi t)\le2\pi^2t^2\) give
\(\ell\inf_{|t|\le\ell}k_\kappa(t)\ge c_I\delta\) for large
\(j\), with \(c_I>0\). The event \(R,S\in I,\ |t|\le\ell\)
implies \(|w|\ge m/2\) and
\[
      |\det(w,z)|=\varepsilon_j^{-1}|\det(X,Y)|
                    \le m\delta/2.
\]
It is therefore contained in the closed set
\(\{m/2\le |w|\le M,\ |z\cdot e_\theta(w)|\le\delta\}\).
The limiting directional measure of this set is \(O_I(\delta^2)\),
since its displacement integral is
\(\mathbb E[|Z_1|1_{\{|Z_1|\le\delta\}}]\).
The upper bound for closed sets and (NC3) now give
\[
 \limsup_j\varepsilon_j^{-1}
                  \iint_{I^2}D_{R,S}(0)\,dP_{\rho_j}
                         \le C_I\delta .
\]
Letting \(\delta\downarrow0\) proves the limit on \(I^2\).

For the remaining pairs, use the absolute comparison following
(NC3). If \(2m\le |w|\le M/2\) and
\(\varepsilon_j|z|\le m\), both endpoint radii lie in \(I\).
The second event fails with Gaussian tail probability
\(o(\varepsilon_j)\). The directional mass outside the first
event tends to zero as \(m\downarrow0\) and \(M\uparrow\infty\),
by tightness and the absence of an atom at the origin on a
simplex interface. This extends the limit to all pairs.
Every subsequence permits this argument and (NC1) is invariant
under the aligning rotations. In particular,
\[
           \iint\|p_R-p_S\|_1\,dP_{\rho_j}=o(\varepsilon_j). \tag{NC4}
\]

## An algebraic inverse estimate for angular rearrangement

For a measurable subset \(B\) of the circle with mass
\(p\in[\eta,1-\eta]\), let \(I_p\) be its centered comparison
arc and let \(\Delta(B)\) be its minimum symmetric-difference
distance from any translate of \(I_p\). Define its self loss
at \(k_\kappa\) by
\[
 L_\kappa(B)=\langle 1_{I_p},k_\kappa*1_{I_p}\rangle
                           -\langle1_B,k_\kappa*1_B\rangle .
\]
For \(\kappa\ge1\), the following bound is uniform over \(B\):
\[
 L_\kappa(B)\ge \tfrac12\kappa^{3/2}
      \min\!\left\{\eta/36,\ \Delta(B)/20,\
                         (2\pi\sqrt\kappa)^{-1}\right\}^{4}. \tag{NC5}
\]
In particular a fixed positive multiple of
\(1/\sqrt\kappa\) mismatch forces a loss of order
\(1/\sqrt\kappa\). The estimate charges all short angular displacements and
has algebraic scaling at large \(\kappa\).

Write \(d_B(h)=\|1_B-\tau_h1_B\|_1\) and
\(H(a)=\int_0^a d_B(h)\,dh\). For \(a\le\min(p,1-p)\) the
deficit from an arc for the box kernel \(1_{\{|t|\le a\}}\)
is \(H(a)-a^2\). All the box deficits are nonnegative by
circular Riesz–Sobolev rearrangement.
[Christ–Iliopoulou, Theorem 1.1](https://arxiv.org/abs/1808.08368)

Suppose \(a\le\eta/36\) and \(H(a)\le(9/8)a^2\).
Smooth \(1_B\) by the unit-mass tent kernel
\((a-|h|)_+/a^2\) to obtain \(v\). Subtracting the two
halves of its derivative and using
\(d_B(2h)\le 2d_B(h)\) gives
\[
 \operatorname{TV}(v)
 \le a^{-2}\int_0^a d_B(2h)\,dh\le9/4,\qquad
 \|v-1_B\|_1\le 2H(a)/a\le9a/4.
\]
The two masses and the last bound give
\(\inf v\le1/16\) and \(\sup v\ge15/16\).
Almost every level strictly between these values is
nontrivial and has perimeter at least two. If almost every
level in \([1/4,3/4]\) needs at least four boundary points,
coarea gives \(\operatorname{TV}(v)\ge11/4\).
Thus some level in \([1/4,3/4]\) is a single arc up to
null sets. Its mismatch from \(B\) is at most
\(4\|v-1_B\|_1\le 9a\). Changing its length to \(p\)
adds at most another \(9a\). This proves
\(\Delta(B)\le18a\) whenever the box deficit is at most \(a^2/8\).

Let \(b\) be the minimum in (NC5). By contraposition the
box deficit exceeds \(a^2/8\) for \(0<a\le b\) if \(b>0\).
On \(0\le a\le(2\pi\sqrt\kappa)^{-1}\), we have
\(k_\kappa(a)\ge\sqrt{8/\pi}e^{-1/2}\sqrt\kappa\)
and \(\sin(2\pi a)\ge4a\). Hence
\(-k_\kappa'(a)\ge 8\pi\sqrt{8/\pi}e^{-1/2}\kappa^{3/2}a\).
Integrate the box deficits against \(-k_\kappa'\) on
\([0,b]\). The constant part of the layer cake cancels and
the remaining box deficits are nonnegative. Integration
gives (NC5), with the coefficient rounded down to \(1/2\).

For a fixed fragmented set the power \(\kappa^{-1/2}\)
is the correct order. For example take
\(B=[0,1/6]\cup[1/2,2/3]\), of mass \(1/3\).
For shifts of magnitude at most \(1/6\) the symmetric
difference is \(4|t|\), twice that of an interval.
The Gaussian scaling of \(k_\kappa\), followed by an
exponentially small tail bound on the other shifts, gives
\[
             \sqrt\kappa\,L_\kappa(B)
                   \longrightarrow \frac{\sqrt{2/\pi}}{2\pi}.
\]
Indeed \(2\pi\sqrt\kappa\,t\) tends to a standard normal
under \(k_\kappa(t)\,dt\), with convergence of its absolute
first moment by the same Gaussian bound.

## From radial agreement to a single angular partition on each circle

Write \(U_\rho(p)\) for the independent centered-arc
envelope and \(C_\rho(p)\) for the stability of the following
ordinary realization. At each radius put the three arcs in
cyclic label order and choose a common rotation so that the
sum of their three lifted center angles is fixed. For two
width vectors \(p,q\), with \(z=p-q\), the resulting three
center shifts on the normalized circle are
\[
        (z_3-z_2,\ z_1-z_3,\ z_2-z_1)/6 .
\]
In comparing one ideal arc pairing to its shifted version,
the smoothed indicator of the other arc lies in \([0,1]\).
The loss is therefore bounded by half the symmetric
difference, which is at most the absolute shift.
Summing gives the finite-rate estimate
\[
       0\le U_\rho(p)-C_\rho(p)
       \le \frac13\iint \|p_R-p_S\|_1\,dP_\rho(R,S).          \tag{NC6}
\]
In particular an actual maximizer with these widths has
angular deficit \(U_\rho(p)-S_\rho(A)\) at most the last
bound. This uses one competitor with all labels assigned
simultaneously on every radius.

Under the more general near-optimality hypothesis of the
theorem, one still has \(U_{\rho_j}(p)-S_{\rho_j}(A^{(j)})
=o(\varepsilon_j)\). To see this, the von Mises operator is
positive semidefinite by its nonnegative Fourier
coefficients. The centered-arc cross energy is at most the
average of its two self energies. For a centered arc of
width \(q\), its self energy is
\[
        q-\int_{\mathbb R/\mathbb Z}
                          k_\kappa(t)\min(|t|,q,1-q)\,dt ,
\]
using \(|t|\le1/2\) on the centered period. Thus the sum of
the self energies for \(p_R\) differs from the sum at
\(p_*=(1/3,1/3,1/3)\) by at most
\(3\int k_\kappa(t)|t|\,dt\). For \(R,S\) on a compact
annulus and all \(p_{R,i}\in[1/4,3/4]\), only
\(|t|>1/4\) contributes to that difference, giving an
exponentially small bound as \(\varepsilon_j\to0\).
The excluded widths have marginal radial probability
tending to zero by Gaussian label convergence. The full
bound divided by \(\varepsilon_j\) is at most
\(C(RS)^{-1/2}\): the elementary upper and lower Gaussian
estimates for \(I_0(\kappa)\) give
\(\int |t| k_\kappa(t)\,dt\le C/\sqrt\kappa\).
For the lower estimate integrate on
\(|t|\le(2\pi\sqrt\kappa)^{-1}\) when \(\kappa\ge1\).
The variable \((RS)^{-1/2}\) has a uniformly bounded
moment of any order in \((1,2)\) by Cauchy–Schwarz and
the fixed radial marginals. Uniform integrability and
exhaustion by annuli prove \(U_{\rho_j}(p)\le
S_{\rho_j}(T)+o(\varepsilon_j)\), as needed.

For a pair of angular slices \(F_R,F_S\), polarize the
positive semidefinite operator at their \(\kappa\).
The aligned-arc pair deficit summed over labels is at least
\[
 \frac12\sum_i\big[L_\kappa(F_{R,i})+L_\kappa(F_{S,i})\big]
       -\frac12\sum_i\|1_{I_{p_{R,i}}}
                         -1_{I_{p_{S,i}}}\|_{k_\kappa}^{\,2}.
\]
Here \(L_\kappa(F_{R,i})\) means the self loss of that
indicator's support, and \(\|h\|_{k_\kappa}^{\,2}
=\langle h,k_\kappa*h\rangle\).
The centered arcs of different widths are nested.
The squared norm in the last term is at most
\(|p_{R,i}-p_{S,i}|\), by the Markov contraction.
It follows from (NC4) and the upper bound on the full angular
deficit that
\[
              \iint\sum_i L_\kappa(F_{R,i})\,dP_{\rho_j}(R,S)
                              =o(\varepsilon_j).           \tag{NC7}
\]

Fix a compact annulus \(I\) and a larger compact annulus
\(J\) containing it in its interior. For \(R\in I\), the
conditional probability of \(S\in J\) tends uniformly to
one, by \(\big||Y|-|X|\big|\le(1-\rho)R+
\sqrt{1-\rho^2}|Z|\) under conditional Gaussian sampling.
On \(I\times J\) we have
\(\kappa\asymp\varepsilon_j^{-2}\).
Apply (NC5) when all widths at \(R\) are in \([1/4,3/4]\).
The self loss controls
\(c_{I,J}\varepsilon_j\sum_i\min\{1,(\Delta(F_{R,i})/
\varepsilon_j)^4\}\) there. The excluded radii have
negligible marginal probability. Integration in (NC7)
therefore gives convergence to zero of the integral of
this truncated fourth power without its factor
\(\varepsilon_j\).

Finally choose per-label arcs \(I_i\) of widths \(p_{R,i}\)
with total approximation error \(E\) within
\(\varepsilon_j^2\) of the minimum. The choices can be made
measurably by using the first suitable centers from a
fixed countable dense list. On the good widths and
\(E<1/4\), overlaps of the arcs have mass at most \(E/2\),
since the original labels are disjoint and each arc has
the correct mass. Thus no arc contains another.
Sort their lifted starts \(a_1<a_2<a_3<a_1+1\) and put
\(b_i=a_i+p_i\). Noncontainment orders the ends as well.
Let \(g_i=a_{i+1}-b_i\) cyclically.
The positive gaps are uncovered intervals of total length
at most \(E/2\), since \(\sum_i1_{I_i}-1\) has mean zero
and \(L^1\) norm at most \(E\). Also \(\sum_i g_i=0\).
The consecutive arcs of these widths starting at \(a_1\)
shift the second and third arcs by \(-g_1\) and \(g_3\).
Their total change from the original three arcs is at
most \(2(|g_1|+|g_3|)\le2E\).
They form a single ordinary circular partition with
mismatch at most \(3E\) from \(F_R\).
The bad-width radii and those with \(E\ge1/4\) have vanishing
marginal probability. This proves (NC2).

Consecutive approximants can also be chosen with their
centers agreeing at the noise length across random neighboring
radii. For the measurable approximants \(J_R\) just
constructed, (NC1), (NC2), and the fixed two marginal laws
give
\[
  \frac{\|J_R-J_S\|_1}{\varepsilon_j}\ \longrightarrow\ 0
       \quad\text{in }P_{\rho_j}\text{ probability on }I^2.
                                                               \tag{NC8}
\]
Indeed the discrepancy is at most the two approximation
errors plus \(\|F_R-F_S\|_1\). On the good widths the circular
distance between the centers of two matched arcs is at most
half their symmetric difference whenever the difference is
less than \(1/2\). To see this, take complements if the two
widths sum to more than one, preserving center distance.
Below distance half the sum of the widths, the symmetric
difference is the larger of twice the center distance and
the difference of the widths. At or beyond that distance
it equals the sum of the widths, which is at least \(1/2\).
The three centers on each good radius have cyclic spacing
at least \(1/4\). Thus (NC8) gives the same cyclic order
with probability tending to one on \(I^2\), as well as
\(o(\varepsilon_j)\) center displacements in probability.

For an actual maximizer the finite-rate versions of the
same comparisons give the direct budget
\[
 \iint\sum_i L_\kappa(F_{R,i})\,dP_\rho
             \le \frac56\iint \|p_R-p_S\|_1\,dP_\rho .
\]
This follows by adding the one-half nested-arc cost to
the one-third competitor bound in (NC6). Together with
(NC3) and (NC5), it gives a finite-correlation test for
fragmentation if near-radial disagreement can be bounded.

## A finite annular test

The directional step has an effective version at fixed
annulus. Write \(b=\|1_A-1_T\|_{L^1(\gamma_2;\ell^1)}\)
after any chosen alignment, and
\(\xi=(S_\rho(T)-S_\rho(A))_+/\varepsilon\).
For \(I=[m,M]\), \(0<\delta<1\) and \(\tau>0\), one has
\[
 \varepsilon^{-1}\iint_{I^2}D_{R,S}(0)\,dP_\rho
       \le C_I\delta+\tau+
                    C_{I,\delta,\tau}(b+\varepsilon+\xi) .  \tag{NC9}
\]
The constants are computable using smooth tests on the
simplex rays. This inequality applies when \(\varepsilon\)
is small enough for the angle comparison preceding (NC4),
which depends only on the chosen annulus.

Here are the tests and the error estimates. Let
\(E_\delta=\{m/2\le |w|\le M,\
|z\cdot e_\theta(w)|\le\delta\}\).
Use compact smooth cutoffs in \(w\) away from zero and in
\(z\), with omitted \(\Lambda\)-mass at most
\(c_I\delta\tau\), where \(c_I\) absorbs the fixed angular
comparison factor. Both tails are ordinary Gaussian
integrals on rays and in the displacement variable.
Within the resulting spatial annulus the three simplex
rays have disjoint thin tubular neighborhoods. For each
tag incident to label \(i\), choose a smooth
\([0,1]\)-valued cutoff in its tube, equal to one on the
retained ray segment, times the sign of the fixed
\(z\)-normal component of \(D1_{T_i}\) on this ray.
The tubes are disjoint. Multiply their sum by the spatial
and displacement cutoffs and by a smooth cutoff of
\(|z\cdot e_\theta(w)|\) which is zero through \(\delta\)
and is one from \(2\delta\). This gives a test \(\psi_i\)
with \(|\psi_i|\le1\), vanishing on \(E_\delta\). It is
smooth in \(w\), with bounded first two derivatives on
its compact support. No derivative in \(z\) is needed.
In the limiting signed directional measure of \(T\) the
loss of these tests is at most \(C\delta^2+c_I\delta\tau\).

For label \(i\), let \(\Lambda_{A,i}^{\mathrm{sgn}}\)
denote the finite signed measure with density
\((1_{A_i}(w+\varepsilon z/2)-1_{A_i}(w-\varepsilon z/2))
\phi_a(w)/\varepsilon\) relative to \(dw\,d\gamma_2(z)\),
where \(a^2=(1+\rho)/2\). For all the chosen tests,
\[
 \sum_i|\Lambda_{A,i}^{\mathrm{sgn}}|(E_\delta)
   \le \frac{2(1-S_\rho(A))}{\varepsilon}
                             -\sum_i\int\psi_i
                                          \,d\Lambda_{A,i}^{\mathrm{sgn}}.
\]
In each signed pairing move the two translations onto
\(\psi_i\phi_a\). The difference caused by replacing \(A\)
with \(T\) is at most \(b\) times the product of the
largest reciprocal Gaussian density on the translated
support, the displacement cutoff radius, and the uniform
\(w\)-gradient bound of \(\psi_i\phi_a\). On that support
the translated difference quotient differs from its
derivative by \(O(\varepsilon)\), using the bounded
second derivative. Replacing \(\phi_a\) and its gradient
by their unit-width values costs \(O(\varepsilon^2)\).
These estimates bound the difference of the finite
pairings from the limiting simplex pairings by
\(C_{I,\delta,\tau}(b+\varepsilon)\).
The exact simplex heat content gives
\(2(1-S_\rho(T))/\varepsilon=\Lambda(\mathbb R^4)+O(\varepsilon)\).
The definition of \(\xi\) adds at most \(2\xi\).
Dividing by the small-angle pairing probability in (NC3)
proves (NC9), with the cutoff errors and \(\tau\) chosen
as above.
[Exact simplex heat content](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)

## Use in a higher-correlation comparison

The estimates supply geometry at the noise length from
global energy saturation and ordinary balance. They also
identify the quantities that must be controlled for a
finite correlation. The finite-rate bounds (NC3), (NC5) and
(NC6) require an upper estimate on disagreement from
nearly radial displacements. The finite test (NC9) reduces the annular estimate to
the aligned label distance and explicit test functions.
Its constants have not been optimized for a useful
rate. The subsequent input for exact optimality is
a simultaneous interface chart, including the junction
and exterior control.
