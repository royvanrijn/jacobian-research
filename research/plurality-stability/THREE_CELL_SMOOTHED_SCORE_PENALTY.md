# Conditional Gaussian centroid penalties for smoothed scores

The identity below bounds a smoothed perimeter with the sharp
binary coefficient at every positive correlation. It also retains
a nonnegative penalty for the joint geometry of the three conditional
label sets. The penalty is explicit and uses the same three scores
and gradients. A sharp balanced rounding statement would be needed
to turn the identity into an unconditional localization radius.

## An exact smoothed perimeter identity

Fix a balanced ordinary Gaussian three-cell partition \(A\) in
dimension at least two, a correlation \(0<r<1\), and set \(s=\sqrt r\), \(h=\sqrt{1-r}\).
Put
\[
 u_i(x)=T_s1_{A_i}(x),\qquad
 m_i(x)=\mathbb E[Z\,1_{A_i}(sx+hZ)],\qquad
 I(p)=\phi(\Phi^{-1}(p)).
\]
Here \(Z\) is standard Gaussian. All \(u_i\) lie strictly between
zero and one. Differentiating the conditional Gaussian density
gives \(\nabla u_i=(s/h)m_i\). Also
\(\sum_i m_i=0\) and \(|m_i|\le I(u_i)\). The last inequality
follows by selecting an upper halfspace in the direction of
\(m_i\), at the prescribed conditional mass \(u_i\).

Define
\[
 F(p)=\sqrt\pi\int_0^p\frac{z(1-z)}{I(z)}\,dz,\qquad
 v_i=F(u_i),\qquad
 \mathcal P_F(A)=\frac12\sum_i\int|\nabla v_i|\,d\gamma .
\]
One has \(F(1)=1\). To see this, substitute \(z=\Phi(t)\).
The integral \(\int_{\mathbb R}\Phi(t)(1-\Phi(t))\,dt\) is the
expected positive part of the difference of two independent
standard Gaussian variables, namely \(1/\sqrt\pi\).
The same substitution and symmetry give \(F(p)+F(1-p)=1\).

Write \(N_r(A)=1-S_r(A)\) and
\[
 E(x)=\sum_i w_i(x)\bigl(I(u_i(x))-|m_i(x)|\bigr),
 \qquad
 w_i(x)=\frac{u_i(x)(1-u_i(x))}{I(u_i(x))}.
\]
The Mehler semigroup and the chain rule give the exact identity
\[
        N_r(A)=\frac{2h}{s\sqrt\pi}\mathcal P_F(A)
                          +\int E(x)\,d\gamma(x).                 \tag{CSP1}
\]
Indeed \(S_r(A)=\int\sum_i u_i^2\,d\gamma\), the integrand of
\(N_r\) is \(\sum_i u_i(1-u_i)\), and
\(|\nabla v_i|=(s/h)\sqrt\pi\,w_i|m_i|\). Thus no midpoint Taylor
estimate is needed for this smoothed quantity. The coefficient is
\(\sqrt{2/\pi}\sqrt{2(1-r)}/\sqrt r\), with the sharp leading
binary constant as \(r\uparrow1\). For a halfspace and its
complement the two conditional centroid inequalities saturate
pointwise.

There is a useful scalar shape property of this composition. For
\(z=|\Phi^{-1}(p)|\), differentiation in \(z\) and equality at zero
give
\[
 p(1-p)=\frac1\pi\int_0^1
           \frac{e^{-(1+t^2)z^2/2}}{1+t^2}\,dt,\qquad
 F'(p)=\sqrt2\int_0^1\frac{e^{-t^2z^2/2}}{1+t^2}\,dt .
\]
The derivative is symmetric about \(1/2\), increases on
\([0,1/2]\), and is bounded above by \(\pi/(2\sqrt2)\).
In particular \(F\) is convex and superadditive on the lower
half-interval, with \(F(1/2)=1/2\). If the largest \(u_i\) is at
least \(1/2\), apply superadditivity to the two smaller scores
and then use complement symmetry. If all three are at most
\(1/2\), convexity gives \(F(u_i)\le u_i\). Both cases give
\(\sum_i v_i\le1\). This is an exact complementary composition
on a binary slice.

## A pointwise joint penalty

At a fixed \(x\) let \(B_i=\{z:sx+hz\in A_i\}\), with masses
\(p_i=u_i(x)\) and conditional centroids \(m_i\). Choose
\(n_i=m_i/|m_i|\) when \(m_i\ne0\) and an arbitrary unit normal
otherwise, and let \(H_i=\{z:n_i\cdot z>\Phi^{-1}(1-p_i)\}\).
Put \(v_i^*=\gamma(H_i\setminus B_i)\); balance of the two masses
gives the same measure for \(B_i\setminus H_i\).

The conditional bathtub deficit satisfies
\[
 I(p_i)-|m_i|\ \ge\ (v_i^*)^2/\phi(0).
\]
In fact it equals the integral of the distance from the quantile
over the two misplaced parts in the \(n_i\) coordinate. Each
side has mass \(v_i^*\) and density bounded by \(\phi(0)\).
Filling the interval closest to the quantile on either side costs
at least \((v_i^*)^2/(2\phi(0))\).

Denote \(O_{ij}=\gamma(H_i\cap H_j)\). Pairwise disjointness
of the \(B_i\) gives \(v_i^*+v_j^*\ge O_{ij}\).
Moreover the three halfspaces have no common point. If some
\(m_i\ne0\), use the relation \(\sum_i|m_i|n_i=0\). For the
thresholds \(t_i=\Phi^{-1}(1-p_i)\) one has
\(\sum_i|m_i|t_i\ge0\). This is immediate when all thresholds
are nonnegative. At most one threshold can be negative, and in
that case the other two are greater than its absolute value,
while \(|m_i|\le\sum_{j\ne i}|m_j|\) for the corresponding
index \(i\). Thus a point lying strictly in all three halfspaces
is impossible. If all centroids vanish, choose directions with
\(n_1+n_2+n_3=0\). The same threshold argument holds with equal
positive weights. The three overlaps are therefore disjoint up
to null sets and
\(\sum_i v_i^*\ge\sum_{i<j}O_{ij}\).
Weighted Cauchy–Schwarz now gives the pointwise lower bound
\[
 E(x)\ge
 \frac1{\phi(0)}
 \max\left\{
 \frac{(\sum_{i<j}O_{ij})^2}{\sum_i w_i^{-1}},
 \ \max_{i<j}\frac{O_{ij}^2}{w_i^{-1}+w_j^{-1}}
 \right\}.                                                       \tag{CSP2}
\]
This keeps the posterior masses and actual conditional centroid
directions in one calculation.

For a simpler bound put \(\eta=\min_i p_i\) and let \(J(\eta)\)
be the bivariate upper-tail probability with both marginal
tail masses \(\eta\) and correlation \(-1/2\).
At least one pair of the three unit directions has dot product
at least \(-1/2\), by expanding \(|n_1+n_2+n_3|^2\ge0\).
The corresponding overlap is at least \(J(\eta)\), by monotonicity
in each tail mass and in correlation. The latter follows by
differentiating the bivariate Gaussian distribution function in
the correlation parameter, which gives the positive joint density
at the thresholds. If a pair has correlation one, take its
limit. Also \(w_i\ge\eta(1-\eta)/\phi(0)\). Hence
\[
                 E(x)\ge \Psi(\eta):=
                 \pi\eta(1-\eta)J(\eta)^2 .                       \tag{CSP3}
\]
It follows from monotonicity that \(E(x)\ge\Psi(\eta_0)\) on
\(\{\min_i u_i\ge\eta_0\}\) for \(0<\eta_0\le1/3\).
For a candidate at least as stable as the simplex, (CSP1) gives
\[
 \mathcal P_F(A)\le
 \frac{s\sqrt\pi}{2h}\left[N_r(T)
       -\Psi(\eta_0)\gamma\{\min_i u_i\ge\eta_0\}\right].          \tag{CSP4}
\]
This is a nonlocal score localization penalty with the exact
Gaussian conditional law.

## What marginal-preserving rounding can give

An ordinary random partition can be produced from three positive
smooth fields \(v_i\) by taking independent standard exponential
clocks \(\xi_i\) and selecting the smallest \(\xi_i/v_i(x)\) at
each \(x\). Its pointwise marginals are
\(q_i=v_i/\sum_jv_j\). With Gaussian cluster perimeter counting
each interface once, its expected perimeter is
\[
 \mathbb E\mathcal P_\gamma
 =\sum_{i<j}\int
      \frac{|v_i\nabla v_j-v_j\nabla v_i|}{(\sum_\ell v_\ell)^2}
                                         \,d\gamma .              \tag{CSP5}
\]
For each pair \(i,j\), coarea integrates its equality surface
\(\xi_i/v_i=\xi_j/v_j=t\) on the portion for which the third
clock is at least \(t v_k\). Change variables from the two
clock coordinates to their ratios. At equality the coarea
factor is \(t|v_i\nabla v_j-v_j\nabla v_i|\) and the exponential
weight is \(e^{-t\sum v_\ell}\). Integrating \(t\) gives
\(1/(\sum v_\ell)^2\). The calculation can be justified on compact
sets by joint coarea in \(x,\xi\), since the ratio difference
has a nonzero derivative in its clock variables. Parameter
transversality makes triple ties surface-null for almost every
clock sample. Exhausting the plane then gives the identity by
nonnegativity. The same formula holds by continuity in a binary
region where one field is identically zero. There the contribution
equals \(\frac12\sum_i|\nabla q_i|\).

For general \(q\), denote its smallest component at a point by
\(q_k\), and the other labels by \(i,j\). The integrand in
(CSP5) is at most
\[
 \frac12\sum_i|\nabla q_i|
   +\frac{q_k}{2}(|\nabla q_i|+|\nabla q_j|)+|\nabla q_k|.
\]
To obtain this, in the \((i,j)\) numerator use
\(\nabla q_i+\nabla q_j=-\nabla q_k\), and average the two
triangle bounds using \((1-q_k)\nabla q_i\) and
\((1-q_k)\nabla q_j\). Bound the other two numerators by the
triangle inequality. This exhibits explicit errors concentrated
in the third component or its gradient.

There is a pointwise obstruction to charging these errors solely
to the noise budget with the sharp binary coefficient. In any
smooth marginal-preserving rounding, expected oriented interface
vectors \(g_{ij}=-g_{ji}\) must obey
\(\sum_{j\ne i}g_{ij}=\nabla q_i\). Their lengths sum to a lower
bound on the expected perimeter density, by the divergence
identity for the indicator gradient. For three equal gradient
lengths at \(120^\circ\), their minimal sum is \(\sqrt3\) times
one gradient length. Indeed the three oriented edge vectors
form a translate of vertices of an equilateral triangle, and
the sum of their distances from zero is minimized at its center
by symmetry and convexity.

At the origin of the regular planar simplex the three \(u_i=1/3\).
Their conditional centroid lengths are
\(m=\sqrt3/(2\sqrt{2\pi})\), at \(120^\circ\).
For the raw \(u\) marginals, in units of \(s/h\), the minimal
expected perimeter density is \(\sqrt3 m=3/(2\sqrt{2\pi})\).
The noise density converted using the sharp coefficient of
(CSP1) is only \(\sqrt\pi/3\), which is strictly smaller.
For the normalized \(F\)-marginals the gradients at the center
are multiplied by \(F'(1/3)/(3F(1/3))>1\).
Here \(3F(1/3)\le1\), and \(F'(1/3)>1\) follows from the
integral representation and \(|\Phi^{-1}(1/3)|<9/20\).
By continuity the strict obstruction occurs on a neighborhood.
Consequently a sharp rounding estimate must exploit an
integrated allowance for the three-phase region, or choose
marginals different from both \(u\) and normalized \(F(u)\).

### Directed fixed-rate evaluation

The checker evaluates (CSP4) with \(\eta_0=1/4\) at \(r=9/10\)
and \(r=19/20\). It uses the exact simplex stability and a
directed positive lower bound for \(J(1/4)\). These are bounds
on the smoothed perimeter surrogate and the measure of a
blended posterior region. Turning them into an orbit distance
or a score-winner basin requires a rounding or a direct
geometric step.

[Directed fixed-rate evaluation](check_three_cell_smoothed_score_penalty.py)
