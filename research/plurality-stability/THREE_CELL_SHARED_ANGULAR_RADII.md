# A shared angular bound for several radii

The full angular optimization on several nearby circles has a common
convex lower bound on disagreement at the angular noise scale.
The bound uses only three limiting interfaces, even when the slices
have arbitrary shapes. Three radii already give a strict, quantified
improvement over independent pair optimization. The correction
can be integrated against the Gaussian radial law.

## One transfer program for a connected graph of slices

Use the normalized angular kernel \(k_\kappa=e^{\kappa\cos\theta}/I_0(\kappa)\)
and the pair cost \(g(t)=\mathbb E|t+Z|\), with \(Z\) standard normal,
as in [AK1](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md#the-full-angular-optimum-at-the-noise-scale).
Let \(a=0,\ldots,m-1\) index slices. Give the unordered pairs
nonnegative weights \(w_{ab}\) with a connected positive-weight graph.
The slice widths are \(p^0_\epsilon+\epsilon h^a_\epsilon/(2\pi)\),
where \(p^0_\epsilon\to p\) in the interior, \(h^0_\epsilon=0\),
and \(h^a_\epsilon\to h^a\in\mathbf1^\perp\). On every used pair let
\(\epsilon^2\kappa_{ab}\to1\).

Write \(V=\{x\in\mathbb R^m:x_0=0\}\). For \(x\in V\) put
\[
 L(x)=\tfrac12\sum_{a<b}w_{ab}|x_a-x_b|,\qquad
 F(x)=\tfrac12\sum_{a<b}w_{ab}g(x_a-x_b).
\]
For a label edge \(ij\) with third label \(k\), give that
edge three vectors \(u_{e,i}\in V\) with \(\sum_i u_{e,i}=0\)
and cost \(F(u_{e,i})+F(u_{e,j})+L(u_{e,k})\).
Use bulk transfers \(v_i\in V\) with \(\sum_i v_i=0\).
At each label impose \(\sum_e u_{e,i}+v_i=-h_i\), with
\(h_i=(h^a_i)_a\in V\). Define \(Q^{\mathrm{sh}}(h)\) as the
minimum of the sum of the three edge costs for \(12,23,31\)
and \(\sum_i L(v_i)\) under these constraints. If \(D_{ab}\) denotes
angular disagreement for two slices, then
\[
 \liminf_{\epsilon\downarrow0}\frac{2\pi}{\epsilon}
    \inf_{\text{one collection of slices}}
                 \sum_{a<b} w_{ab}D_{ab}
 \ \ge\ Q^{\mathrm{sh}}(h).                                 \tag{SA1}
\]
The bound does not require that several slices can simultaneously
realize prescribed thin-strip transfers at each interface.

For the proof, bounded scaled loss gives the pairwise mollification
and bounded-variation estimates in AK1 along every used edge.
Connectivity gives a common limiting finite-perimeter circular
partition and \(\|f^a_i-f^b_i\|_1=O(\epsilon)\) for every \(a,b\).
The measures \((f_i^0-f_i^a)d\theta/\epsilon\) admit joint weak
limits. Their angular boundary atoms give the vectors \(u_{e,i}\),
and the total masses off the atoms give the vectors \(v_i\).
At each pair \((a,b)\) the signed measure difference from
AK1 is the difference of these limits. Its boundary terms
are the pairwise \(g\) costs on the two active labels and the
absolute difference on the third label. Its off-interface cost
is bounded below by the absolute difference of the bulk masses.
Summing the lower bounds gives the program in (SA1) with
one edge for each occurrence in the common limiting cyclic word.
The Gaussian density, compactness and Fatou arguments in AK1
are unchanged when \(\epsilon^2\kappa_{ab}\to1\) or the base
widths converge to a positive vector. Recovery of the
individual pair limits still works with these base widths by
changing the macroscopic arc lengths.

Here is why one may retain just the triangle in (SA1).
Deleting a redundant edge and pooling its vectors into \(v_i\)
decreases the program cost, by \(F\ge L\) and the triangle
inequality for \(L\). The even degrees of a cyclic word reduce
the possibilities to a triangle or a doubled path, as in AK1.
To compare them, note that \(L\) is a norm on \(V\) and its
convex conjugate is zero on its compact dual unit ball \(K\)
and infinite outside. Since \(0\le F-L\le
\frac12 g(0)\sum w_{ab}\), the function \(\Psi=-F^*\) is
nonnegative on \(K\) and the conjugate is finite exactly there.
For prices \(\lambda_i\in V^*\), dual feasibility of the
centered bulk cost means precisely that
\(\mathcal K_\lambda=\{\eta:\lambda_i-\eta\in K\text{ for all }i\}\)
is nonempty. The dual reward of an edge \(ij\) is
\[
 B_{ij}(\lambda)=\max_{\eta\in\mathcal K_\lambda}
                     [\Psi(\lambda_i-\eta)+\Psi(\lambda_j-\eta)].
\]
These formulas follow by dualizing the sum-zero constraint on
each edge and on the bulk. All primal summands are finite
continuous convex functions, and the dual feasible sets for
the common shift are compact. The total dual objective is
\(-\sum_i\langle \lambda_i,h_i\rangle+\sum_e B_e(\lambda)\).
At a maximizer for \(B_{jk}\), the two terms in \(B_{ij}+B_{ik}\)
are at least \(B_{jk}\) because \(\Psi\ge0\). Thus every doubled
path has cost at least the triangle cost.

## Exact shared cost for sufficiently small equal-pair drifts

Suppose \(h^a=(2t_a,-t_a,-t_a)\), with \(t_0=0\). The triangle
program in (SA1) reduces to the scalar convex minimization
\[
 \min_{u\in V}\sum_{a<b}w_{ab}
 \left[2g(t_a-t_b-u_a+u_b)+g(u_a-u_b)+|u_a-u_b|\right].
                                                               \tag{SA2}
\]
To see this, average the triangle transfers under exchange of
labels \(2,3\) and use convexity. The three edge vectors
can be written as \((A,B,C),(A,C,B),(-2u,u,u)\) with
\(A+B+C=0\), and the bulk vectors as \((v,-v/2,-v/2)\).
Replace \(B,C\) by \(B+C,0\), using \(F(B+C)\le F(B)+L(C)\).
This keeps each label's total transfer. The balance constraint
is now \(A=-t+u-v/2\). Absorb \(v\) into the two equal edge
vectors by replacing \(A\) by \(-t+u\) and setting \(v=0\).
The change of their cost \(4F(A)\) is at most \(2L(v)\),
which is bounded by the removed bulk cost. The remaining
objective is \(4F(t-u)+2F(u)+2L(u)\), giving (SA2).

The candidate \(u=0\) minimizes (SA2) exactly when
\[
 2\left|\sum_{a\in B,\ b\notin B} w_{ab} g'(t_a-t_b)\right|
                    \le \sum_{a\in B,\ b\notin B} w_{ab}
 \quad\text{for every cut }B\subset\{0,\ldots,m-1\}.             \tag{SA3}
\]
Here \(w_{ab}=w_{ba}\) in the sums over a cut.
Necessity follows by testing the directional derivative at zero
with either sign of the indicator of \(B\) modulo constants.
For sufficiency, shift any direction by a constant so it is
nonnegative, and express it as an integral of its superlevel
indicators. Integrating the cut inequalities bounds the
linear derivative of the smooth terms by the graph
absolute-difference penalty. Convexity then gives the minimum.
The value at \(u=0\) is the true shared limiting disagreement:
starting from a common consecutive partition, slide the two
ends of label 1 by opposite amounts \(\epsilon t_a\)
in slice \(a\), leaving the opposite endpoint fixed. This
recovers the costs \(2g(t_a-t_b)+g(0)\) simultaneously. The
\(o(\epsilon)\) corrections to prescribe the original widths
cost \(o(\epsilon)\) in the finite sum.

For three slices take \((t_0,t_1,t_2)=(0,H,2H)\) with
\(2/5\le H\le41/100\) and unit pair weights. Condition (SA3)
holds because the middle cut is balanced and
\(g'(H)+g'(2H)<(4/5)(3H)<1\).
It also holds if \(w_{01}=w_{12}=w\) and \(0<w_{02}\le w\),
since the endpoint checks use a smaller weight on the larger
value \(g'(2H)\). Both short-pair optima are consecutive,
since \(g'(H)<1/2\), or directly by the price
\((-g'(H),0,0)\) in AK1. Yet the long pair benefits
from a thin strip by (AK2). To give a quantitative bound,
subtract the AK2 test cost with \(u=1/40\) from
\(2g(2H)+g(0)\). The difference is at least
\[
 \frac1{40}
 \left[\frac32\Bigl(\frac{31}{40}
                -\frac{(31/40)^3}{6}\Bigr)-1-\frac1{40}\right]
 >\frac1{2000}.
\]
We used \(g'(2H-v)\ge (3/4)(31/40-(31/40)^3/6)\) and
\(g'(v)\le v\) for \(0\le v\le1/40\), from
\(g'(y)=2\int_0^y\phi(t)dt\) and \(e^{-t^2/2}\ge1-t^2/2\).
Consequently the shared optimization recovers the *entire*
independent-pair gain in the long edge at this scale. Its
leading gap over the sum of independent pair minima exceeds
\(w_{02}/2000\) in the \(2\pi/\epsilon\) normalization.

## Applying a three-radius correction at finite correlation

Let \(P_\rho\) be the joint law of \((|X|,|Y|)\).
At prescribed radii \(r_0,r_1,r_2\), let \(J_\rho\)
be the sum of the three independent optimal angular
agreements minus the optimal sum for one shared collection.
Here each kernel has its actual parameter
\(\kappa_{ab}=\rho r_a r_b/(1-\rho^2)\).
The gap \(J_\rho\) is nonnegative. It is measurable as a
function of the widths and kernel parameters: the angular
suprema are continuous, using relabelling of portions to
change prescribed masses and uniform convergence for the
kernels at finite parameters.

For any finite positive measure \(M\) on triples of radii
whose sum of the three ordered pair marginals is dominated
by \(P_\rho\), every planar partition of profile \(p\) satisfies
\[
 S_\rho(A)\ \le\ {\cal U}_\rho(p)-\int J_\rho\,dM.             \tag{SA4}
\]
In fact the pair envelope minus the angular agreement of
\(A\) is pointwise nonnegative. Its three values on a triple
sum to at least \(J_\rho\). Integrate this inequality and use
marginal domination. The correction works at each fixed
correlation, with no truncation of the Gaussian kernel.

For example, suppose \(p=(x,(1-x)/2,(1-x)/2)\) is \(C^1\)
on a compact positive-radius interval where \(0<x<1\)
and \(x'>0\). Choose a smaller interval \(I\) of positive
length on which \(x'\) is bounded away from zero.
For \(d=1-\rho^2\), take
\[
 r_j=r+j z\sqrt d,\qquad r\in I,\quad
          \pi r x'(r)z\in[2/5,41/100],\quad j=0,1,2.
\]
Use the pushforward of Lebesgue measure \(dr\,dz\) on this
domain, multiplied by a fixed small constant. For sufficiently
high correlations it meets the marginal domination of (SA4):
the map \((r,z)\mapsto(r_a,r_b)\) has determinant
\((b-a)\sqrt d\). All pair marginals thus have densities
bounded by a constant times \(1/\sqrt d\) on a compact
positive-radius annulus with \(|r_a-r_b|\le C\sqrt d\).
The Gaussian joint radial density there is bounded below
by a positive constant times \(1/\sqrt d\). To see the lower
bound, the conditional second-radius density at \(s\) is
\((s/d)e^{-(s^2+\rho^2 r^2)/(2d)} I_0(\rho rs/d)\).
For \(\kappa\ge1\), the integral over
\(|\theta|\le\kappa^{-1/2}\) in \(I_0(\kappa)\) gives
\(I_0(\kappa)\ge c e^\kappa/\sqrt\kappa\).
The remaining exponential is
\(e^{-(s-\rho r)^2/(2d)}\), bounded below on this support.
This gives a common scaling of \(M\) valid as \(\rho\uparrow1\).

Take \(\epsilon=\sqrt d/r\) on each fixed triple parameter
\((r,z)\). The prescribed widths have scaled increments
converging to those in the three-circle example, and
\(\epsilon^2\kappa_{ab}\to1\).
Fatou and the explicit three-circle gap give a positive lower bound on
\(\liminf \int J_\rho\,dM/\sqrt d\).
Thus the three-radius correction charges a definite
part of the overly optimistic pair envelope at its leading
scale. This includes the translated core profile in AK3.
The argument also applies with \(x'<0\) by reversing the
order of increments.

## Exact leading independent-pair loss for a Lipschitz profile

Let \(p\) be globally Lipschitz on the physical radius.
At a.e. \(r\) set \(b=2\pi r p'(r)\).
Define \(C(p,h)\) to be the AK1 triangle value when all three
entries of \(p\) are positive, \(2g(h_i/2)\) when two are
positive including index \(i\), and zero when only one is
positive. In the binary case the vanishing label has
\(h_k=0\) for the derivatives used below. Then
\[
 \lim_{\rho\uparrow1} \frac{1-{\cal U}_\rho(p)}{\sqrt{1-\rho^2}}
   =\frac1{2\pi}\int_0^\infty e^{-r^2/2}\,
                      \mathbb E_Z C(p(r),b Z)\,dr .         \tag{SA5}
\]
Condition on \(r\) and use
\(s=|(\rho r,0)+\sqrt{1-\rho^2}\,z|\) with standard
Gaussian \(z\in\mathbb R^2\). For fixed \(r>0,z\), the
angular noise length \(\epsilon\sim\sqrt{1-\rho^2}/r\)
and \(2\pi(p(s)-p(r))/\epsilon\to b z_1\) at differentiability
radii. Interior widths give the limit by AK1. A label with
zero width has zero derivative at almost every such radius.
Its width at \(s\) is \(o(\epsilon)\) and may be reassigned to an
active label at \(o(\epsilon)\) disagreement cost. With two
active labels, circular rearrangement aligns the arcs by their
centers and their two endpoints each give the stated binary
cost. With one active label the fixed slice always has that
label and the other slice misses it only on a set of
\(o(\epsilon)\) mass.

For domination, test the pair with fixed cyclic-order arcs.
Their width change costs at most a constant times
\(\operatorname{Lip}(p)|s-r|\); the angular rotation costs at
most a constant times \(1/\sqrt\kappa\), by the normalized
von Mises tail estimate in AK1. On \(s\ge r/2\) this gives a
bound \(C/r\) on the scaled rotation term. On \(s<r/2\),
for \(\rho\ge.9\) one has \(r\le (5/2)\sqrt d\,|z|\)
with \(d=1-\rho^2\), so use the trivial disagreement bound
\(1\le(5/2)\sqrt d\,|z|/r\) instead. Also
\(|s-r|/\sqrt d\le r+|z|\). These bounds are integrable
under \(r e^{-r^2/2}dr\,d\gamma_2(z)\), which proves (SA5).

For equal-pair profiles the triangle value in (SA5) is a
scalar optimization. Write \(Q(H)=Q_{\{12,23,31\}}((2H,-H,-H))\)
and \(H_0=\Phi^{-1}(3/4)\), and let \(G(H)=2g(H)+g(0)\). With \(\psi\) as in AK1,
\[
 Q(H)=\max_{0\le s\le1}
      \{2|H|s+4\psi(s)+2\psi((2s-1)_+)\}.
\]
Indeed average the dual prices under exchange of labels 2
and 3 by concavity, then take \(\lambda=(-s,0,0)\) for
\(H\ge0\). The edge rewards for this price give the formula.
For \(|H|\le H_0\) the optimum has \(s=g'(|H|)\) and
value \(G(|H|)\). Above \(H_0\) the optimum is the unique
\(s>1/2\) satisfying
\(|H|=\Phi^{-1}((1+s)/2)+\Phi^{-1}(s)\), by differentiation.
In that range (AK2) gives \(Q(H)<G(|H|)\).

In particular, for a globally Lipschitz equal-pair profile
satisfying the slope condition of (PF2), the entire leading
gap between the independent envelope and the best shared
realization is
\[
 \lim_{\rho\uparrow1}\frac{{\cal U}_\rho(p)-S^*_\rho(p)}
                              {\sqrt{1-\rho^2}}
 =\frac1{2\pi}\int_{\{0<x<1\}}\!\! e^{-r^2/2}
                  \,\mathbb E_Z[G(|uZ|)-Q(uZ)]\,dr,
 \qquad u=\pi r x'(r).
\]
This follows from (PF2)–(PF3) and (SA5) since
\(\mathbb E g(uZ)=g(0)\sqrt{1+u^2}\).
Two-color and one-color radii have the same leading terms
for both problems. The gap is positive if \(x'\ne0\) on a
positive-measure subset of the three-color radii, since
\(|uZ|>H_0\) has positive probability there.
[Sharp shared-profile perimeter limit](THREE_CELL_POLAR_PERIMETER_FLOW.md#exact-leading-stability-over-all-realizations-of-a-profile)
