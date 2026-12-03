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

## Directed fixed-rate evaluation

The checker evaluates (CSP4) with \(\eta_0=1/4\) at \(r=9/10\)
and \(r=19/20\). It uses the exact simplex stability and a
directed positive lower bound for \(J(1/4)\). These are bounds
on the smoothed perimeter surrogate and the measure of a
blended posterior region. Turning them into an orbit distance
or a score-winner basin requires a rounding or a direct
geometric step.

[Directed fixed-rate evaluation](check_three_cell_smoothed_score_penalty.py)

## An integrated obstruction for both natural marginal choices

The pointwise barycenter comparison can be strengthened to an
integrated obstruction for the smoothed regular simplex. Let
\(T\) be the regular planar simplex and take \(c_i\) to be its
unit sector bisectors divided by \(\sqrt3\). Then
\(|c_i-c_j|=1\), and \(c_j-c_i\) is the outward normal from
\(T_i\) to \(T_j\) on their interface. Gaussian divergence
gives, for every ordinary Gaussian partition \(B\) of finite
perimeter,
\[
                 \mathcal P_\gamma(B)\ge
                     \sum_i\int (c_i\cdot x)1_{B_i}\,d\gamma .
                                                                  \tag{CSP6}
\]
Indeed the boundary contribution across a pair interface
is \((c_j-c_i)\cdot N_{ij}\), at most one. This is an equality
for \(T\) and for every common translate of \(T\).
The estimate is independent of the volumes of \(B\).

For random ordinary rounds with the raw marginals
\(u_i=T_s1_{T_i}\), integration of (CSP6) and
\(T_s(c_i\cdot x)=s(c_i\cdot x)\) give
\[
 \mathbb E\mathcal P_\gamma(B)\ \ge\ s\mathcal P_\gamma(T).
                                                                  \tag{CSP7}
\]
This bound is attained by choosing the label of \(sx+hZ\)
using the same standard Gaussian \(Z\) at every \(x\).
Each sample is a translate of \(T\) and attains (CSP6).

The same lower bound holds for the normalized \(F\) marginals
\(q_i=F(u_i)/\sum_j F(u_j)\). To see this, order the labels by
\(c_i\cdot x\). The raw scores \(u_i\) have that order by
reflection across each reference pair line. For the pair \(i,j\),
compare the conditional Gaussian kernel at a point of \(T_i\)
and at its reflection into \(T_j\). The sign of the kernel
difference is the sign of \((c_i-c_j)\cdot x\).
The ratios \(F(u_i)/u_i\) are also in that order. On
\([0,1/2]\) this follows from convexity and \(F(0)=0\).
If one score exceeds \(1/2\), its ratio is at least one
by complement symmetry and the others have ratio at most one.
Writing \(q_i=u_i a_i/\sum_j u_j a_j\) with these ordered
ratios \(a_i\), the covariance identity
\[
 \sum_i\bigl(q_i-u_i\bigr)(c_i\cdot x)
 =\frac{\sum_{i,j}u_i u_j(a_i-a_j)
             ((c_i-c_j)\cdot x)}{2\sum_i u_i a_i}\ge0
\]
proves the comparison in (CSP6) pointwise in \(x\).

For every \(9/10\le r<1\), the sharp budget in (CSP1)
is strictly below (CSP7). In fact with \(h=\sqrt{1-r}\),
\[
 N_r(T)\le \frac{3h}{\sqrt2\pi}-\frac{3h^2}{8\pi^2},
 \qquad
 s\mathcal P_\gamma(T)-\frac{s\sqrt\pi}{2h}N_r(T)
       \ge \frac{3 s h}{16\pi^{3/2}} .                           \tag{CSP8}
\]
For the noise bound set \(\theta=\arccos r=2\arcsin(h/\sqrt2)\)
and \(b=\arccos(r/2)\). The simplex formula yields
\[
 N_r(T)=\frac3{4\pi^2}
       \big[2\pi\theta-\theta^2+b^2-\pi^2/9\big].
\]
The bounds
\(\theta^2\ge2h^2\),
\(b-\pi/3\le h^2/\sqrt3\), and
\[
  0\le\theta-\sqrt2h\le
         \frac{h^3}{6\sqrt2(1-h^2/2)^{3/2}}
\]
follow from the derivative of \(\arccos\) and integration of
the bound \((1-z^2)^{-1/2}-1\le z^2/[2(1-z^2)^{3/2}]\).
After factoring \(h^2\), the improvement in the square bracket
over \(2\pi\sqrt2 h\) is at least
\[
  2-\frac{2\pi}{3\sqrt3}
     -\frac{h^2}{3}
     -\frac{2\pi h}{6\sqrt2(1-h^2/2)^{3/2}} .
\]
This decreases in \(h\) and its value at \(h=1/\sqrt{10}\)
is strictly greater than \(1/2\), as checked below.
The perimeter of \(T\) is \(3/(2\sqrt{2\pi})\), proving
the second bound in (CSP8). Thus the integrated rounding
excess is at least of order the noise length for these
marginals, even on the reference simplex.

### Altering the strongly blended core alone cannot remove the excess

There is a fixed-rate refinement. Suppose a random rounding
of the smoothed simplex preserves either of these marginal
maps outside \(\{\min_i u_i\ge1/4\}\). It may prescribe arbitrary
marginals on that set. For any \(x\), at least one sector is
at Euclidean distance at least \((\sqrt3/2)|x|\). Indeed its
angle to the vector \(x\) is at least \(\pi/3\) and the minimum
distance to its cone is then at least \((\sqrt3/2)|x|\).
The supporting halfspace separating \(sx\) from that sector
bounds its conditional mass by
\(\Phi(-(\sqrt3/2)s|x|/h)\).
Thus the strongly blended set lies inside a disk of radius
\[
 R_0=\frac{2 h}{\sqrt3 s}\Phi^{-1}(3/4).
\]
Changing any label marginals within this disk can decrease the
calibrated lower bound in (CSP6) by at most
\(\int_{B_{R_0}} |x|d\gamma_2\le R_0^3/3\).
The first inequality uses \(|c_i-c_j|=1\), and the second uses
\(d\gamma_2=R e^{-R^2/2}dR\) after angular integration.
The checker compares this last bound to the exact excess
in (CSP7) at \(r=9/10,19/20\), using
\(\Phi^{-1}(3/4)<27/40\).

At each rate altering only the strongly blended core still
leaves a strictly positive integrated excess above the sharp
smoothed-score budget. This rules out a particular exact
rounding strategy. It permits an explicit integrated rounding
allowance of order the noise length or changes on less strongly
blended slices.


A related consequence of (CSP8) is an asymptotic obstruction
to modifying these marginals only inside a shrinking centered
disk. Its radius must be at least
\[
       \left(\frac{9s h}{16\pi^{3/2}}\right)^{1/3}
\]
to have any chance of removing the entire integrated excess,
since the calibrated change is at most \(R^3/3\).
In particular no disk of radius
\(O(h\sqrt{\log(1/h)})\) can remove that excess as \(r\uparrow1\).
This concerns an exact zero-allowance target. It is consistent
with a rounding estimate that keeps a quantified additive
order-\(h\) error.


## A quantitative rounding allowance and a balance repair

Put \(L=\pi/(2\sqrt2)\), \(C_0=\sqrt{2/e}\log(2)/2\), and
\(\eta=\min_i u_i\). The expected perimeter in (CSP5) satisfies
the pointwise density bound
\[
  \frac12\sum_i|\nabla v_i|+\frac{s}{h}\mathcal R(\eta),
                                                                  \tag{CSP9}
\]
where
\[
 \begin{split}
 \mathcal R(\eta)={}&
 L\phi(0)\left[\frac1{1-L\eta}
              +\frac{\eta}{(1-L\eta)^2}-1\right]\\
 &+\left[\frac1{1-L\eta}-\tfrac12\right]
                      \sqrt\pi\,\eta(1-\eta)
   +\frac{C_0\eta+L I(\eta)}{2(1-L\eta)} .
 \end{split}
\]
In particular the allowance is \(O(I(\eta)+\eta)\) as \(\eta\)
tends to zero. This uses no uniform modulus for \(F'\) at zero.
For an elementary explicit upper bound on the Mills function,
use \(I(p)\le p(\sqrt{2\log(1/p)}+\sqrt{\pi/2})\) when
\(p\le1/2\). Indeed for \(z=-\Phi^{-1}(p)\ge0\),
\(\phi(z)=zp+\int_0^\infty\Pr(Z\ge z+t)\,dt\) and
\(\Pr(Z\ge z+t)\le p e^{-t^2/2}\), while \(z\le\sqrt{2\log(1/p)}\).

For the proof label the scores as \(u_k=\eta\le u_j\le u_i\).
Put \(\sigma=\sum_\ell v_\ell\). Complement symmetry and
the Lipschitz bound give \(v_i+v_j\ge1-L\eta\), hence
\(\sigma\ge1-L\eta\). Also \(v_k\le\eta\).
Differentiating the integral formula for \(F'\) gives
\[
              |I(p)F''(p)|\le C_0 .
\]
Indeed \(|z|t e^{-|z|^2t^2/2}\le e^{-1/2}\), and the remaining
integral is \(\sqrt{2/e}\int_0^1 t/(1+t^2)\,dt\).
Now \(F'(u_i)=F'(u_j+\eta)\), and \(I(v)\ge I(u_j)\) between
\(u_j\) and \(u_j+\eta=1-u_i\). This last property uses
\(u_j\le u_i\) and symmetry and unimodality of \(I\).
Consequently
\[
 \begin{split}
 |\nabla(v_i+v_j)| &\le (s/h)(C_0\eta+L I(\eta)),\\
 |\nabla v_k| &\le (s/h)\sqrt\pi\,\eta(1-\eta),\\
 |\nabla v_i|+|\nabla v_j| &\le (s/h)2L\phi(0).
 \end{split}
\]
For the first line use \(\nabla u_i+\nabla u_j=-\nabla u_k\)
and \(|\nabla u_\ell|\le(s/h)I(u_\ell)\).
For the second, apply the latter bound directly to the formula
for \(F'\).

For the pair \((i,j)\), averaging the two representations of
its clock numerator using \(\nabla v_i\) and \(\nabla v_j\)
bounds it by
\[
 \tfrac12(v_i+v_j)
  (|\nabla v_i|+|\nabla v_j|+|\nabla(v_i+v_j)|).
\]
The remaining two numerators sum to at most
\(v_k(|\nabla v_i|+|\nabla v_j|)+(v_i+v_j)|\nabla v_k|\).
Divide by \(\sigma^2\), subtract
\(\tfrac12\sum_\ell|\nabla v_\ell|\), and insert the preceding
bounds to get (CSP9).
Together with (CSP1) the full rounding allowance above the
sharp binary budget is
\((s/h)\int[\mathcal R(\eta)-(\sqrt\pi/2)E(x)]\,d\gamma(x)\).
The term \(E(x)\) can be bounded below using (CSP2) or (CSP3).
In using a separate measure estimate for \(\{\eta\ge\eta_0\}\)
one may cap \(\mathcal R\) by the uniform upper bound
\[
      C_*=\frac{2\sqrt\pi}{3(1-L/3)}
\]
on the clock density in units of \(s/h\).
This bound follows by estimating the clock numerators by
\(\sigma\sum|\nabla v_i|\) and then using
\(\sum u_i(1-u_i)\le2/3\).

The expected label mismatch of the clocks from the original
partition has a direct bound
\[
       D:=\mathbb E\,\gamma(B\ne A)\le L N_s(A).
                                                                  \tag{CSP10}
\]
Indeed \(q_i\ge F(u_i)\) and \(1-F(u_i)\le L(1-u_i)\).
The ordinary Gaussian average of \(1-u_{A(x)}(x)\) is
exactly \(N_s(A)\).

### Exact balance by translation under coarse localization

Suppose \(d(A,T)\le1/200\) for an aligned simplex \(T\),
where \(d\) is Gaussian label mismatch. If an ordinary
realization \(B\) has \(\gamma(B\ne A)=\delta\le1/200\),
it admits an exactly balanced common translate \(B+z\)
with \(|z|\le10\delta\).

For this, the derivative of the Gaussian mass map of \(B+z\)
at zero is the negative centroid matrix of \(B\).
Its distance in operator norm from the simplex centroid
matrix is at most \(\sqrt{2d(B,T)}\le\sqrt{1/50}\), by the
linear Hermite projection bound. The smallest singular
value of the simplex centroid map is \(3/(4\sqrt\pi)\).
Thus the inverse mass derivative, between the plane and
the centered label space, has norm less than \(4\).
The mass map has Hessian norm at most \(\sqrt2\) everywhere.
Indeed each Hessian component on a pair of unit directions
is the integral of a centered quadratic Gaussian monomial
over a translated cell. Its square is bounded by twice that
cell's mass by Cauchy–Schwarz. Sum over the disjoint cells.
The difference of the original masses from \(1/3\)
has label Euclidean norm at most \(\sqrt2\delta\).
Subtracting the mass error times the inverse derivative at
zero from the identity is a contraction on \(B_{1/16}\),
with Lipschitz factor at most \(\sqrt2/4\) and center
displacement at most \(4\sqrt2\delta\).
It maps this ball into itself and its fixed point satisfies
\(|z|\le10\delta\).

For this translate the perimeter increase is bounded by
\[
  10\delta \int (|x|+1/16)e^{|x|/16}\,d\mathcal P_\gamma(B)(x).
                                                                  \tag{CSP11}
\]
This follows by differentiating the Gaussian surface-density
factor \(e^{-t z\cdot x-t^2|z|^2/2}\) along the translation.
The additional label mismatch has the analogous bound
with integrand \(e^{|x|/16}\), by integrating the interface
sweep. Both bounds concern actual finite-perimeter
realizations. Finite expected perimeter follows from (CSP5).

For any \(0<u\le1/200\), perform this correction on clock
realizations of mismatch at most \(u\) and use \(T\) on
the remainder. The latter event has probability at most
\(D/u\) by (CSP10). If an upper bound \(Q\) on the uncorrected
expected perimeter is available, the weight \(W(x)=
(|x|+1/16)e^{|x|/16}\) satisfies, for every \(R>0\),
\[
 \mathbb E\int W\,d\mathcal P_\gamma(B)
       \le W(R)Q+(s/h)C_*\int_{|x|>R}W(x)\,d\gamma .
\]
This follows from the uniform clock density bound after
truncating the weighted integral to a disk. These estimates
give a fully quantitative expected perimeter and mismatch
for the balanced rounding, conditional on the coarse
localization and the actual triple-region allowance. The
translation is a measurable function of the clock sample
by contraction iteration. In particular with
\(Q_W=W(R)Q+(s/h)C_*\int_{|x|>R}W\,d\gamma\) the balanced
expected perimeter is at most \(Q+10u Q_W+
\mathcal P_\gamma(T)D/u\), and its expected mismatch to \(A\)
is at most \(D+10u Q_W/(1/16)+D/(200u)\).
The coarsely localized near-one setting can keep these errors
small by choosing the truncation and the accepted mismatch
together. These inequalities alone do not control the
blended-region allowance for an arbitrary winner at \(9/10\)
or \(19/20\).


## Priced joint support and a uniform penalty on the blended region

At a fixed smoothing center use the conditional partition \(B_i\)
and centroids \(m_i\) from (CSP2), with \(p_i=u_i(x)\) and
\(n_i=m_i/|m_i|\) when this is defined. Put \(v_i=w_i n_i\)
and \(\phi_0=\phi(0)\). For arbitrary real prices \(\lambda_i\)
define
\[
 P(v,\lambda)=\sum_i p_i\lambda_i+
                    \mathbb E\max_i(v_i\cdot Z-\lambda_i).
\]
The shared assignment gives the exact decomposition
\[
 E(x)=\sum_i p_i(1-p_i)-P(v,\lambda)+
       \mathbb E\left[\max_j(v_j\cdot Z-\lambda_j)
                -(v_{B(Z)}\cdot Z-\lambda_{B(Z)})\right].
                                                                  \tag{CSP12}
\]
Here \(B(Z)\) is the conditional label. The last term, the priced
assignment regret, is nonnegative. Minimizing \(P(v,\lambda)\)
uses the three prescribed masses together. The maximum in \(P\)
depends on at most two Gaussian directions after subtracting the
common linear score \(v_1\cdot Z\).

For pairwise distinct \(v_i\), the minimum exists and its ordinary
score-winner partition has the prescribed masses. Indeed, Jensen
gives \(P(v,\lambda)\ge\sum_i p_i(\lambda_i-\min_j\lambda_j)
\ge\min_i p_i\,(\max_i\lambda_i-\min_i\lambda_i)\). Thus \(P\) is
coercive on centered prices. Score ties are Gaussian-null, so
differentiating in each price at the minimum gives the mass
equations. This proves that the minimum is the exact support of
the conditional first moments at these masses. Inequality
(CSP12) remains valid for coincident vectors.

Let \(W\) be the winner partition for any prices and distinct
vectors, and let \(d_B=\gamma(B\ne W)\).
If a point has the wrong label and score regret at most \(t\),
some pair of scores differs by at most \(t\). The difference
for \(i,j\) has density bounded by \(\phi_0/|v_i-v_j|\),
including for nonzero price difference. With
\(C=2\phi_0\sum_{i<j}|v_i-v_j|^{-1}\), integration of the tail
bound \((d_B-Ct)_+\) gives
\[
 E(x)\ge \sum_i p_i(1-p_i)-P(v,\lambda)+\frac{d_B^2}{2C}.
                                                                  \tag{CSP13}
\]
The conditional score penalty thus charges the difference from
the fitted winner as well as the loss forced by the prescribed
masses and directions.

A uniform bound follows from the simpler unweighted support
with vectors \(n_i\). For any three real numbers, their range
is half the sum of their three absolute pair differences.
Symmetry of the Gaussian linear scores therefore gives
\[
 K(n):=\mathbb E\max_i n_i\cdot Z
  =\frac{\phi_0}{2}\sum_{i<j}|n_i-n_j|
  \le K_*:=\frac{3\sqrt3}{2}\phi_0.
\]
The final inequality uses
\(\sum_{i<j}|n_i-n_j|^2=9-|\sum_i n_i|^2\).
Every conditional partition satisfies \(\sum_i|m_i|\le K(n)\),
even when some \(m_i=0\). At the mass barycenter the exact
resulting penalty is
\((2/9)[3I(1/3)-K_*]/I(1/3)\). The centered regular
tripod attains it. With directed quantile bounds this quantity
exceeds \(3/100\).

We claim throughout the entire mass region \(p_i\ge1/4\) that
\[
                         E(x)\ge\frac1{800}.                     \tag{CSP14}
\]
First suppose \(p_{\max}\le12/25\). The function \(I\) is concave
because \(I''=-1/I\). Its sum has a minimum over this mass
polytope at a permutation of \((1/4,27/100,12/25)\), as seen by
fixing two box bounds at a vertex. The directed gap between this
sum and \(K_*\) exceeds \(1/100\).

Now suppose \(p_i>12/25\) for some \(i\). Set
\(D=3\sqrt3-\sum_{j<k}|n_j-n_k|\).
If \(D\ge1/40\), then \(K(n)\le K_*-49/10000\).
Otherwise
\(\sum_{j<k}(|n_j-n_k|-\sqrt3)^2\le2\sqrt3 D\), so all
side lengths lie in \((7/5,41/20)\). These points form a
nondegenerate triangle. By the cosine law its internal angle
\(\alpha_i\) at \(n_i\) satisfies \(1-\cos\alpha_i>9/50\) and
therefore \(\alpha_i>3/5\). For the unpriced directional scores
\(n_j\cdot Z\), the winner mass of \(i\) is the exterior angle
\((\pi-\alpha_i)/(2\pi)\), by projecting onto the triangle plane
and using rotational invariance there. Consequently the mass
of \(B_i\) outside that winner cell exceeds \(3/40\).
On \(B_i\) the positive regret has sublevel mass at most
\(2\phi_0t/(7/5)\), by the two differences
\((n_j-n_i)\cdot Z\in(0,t]\), \(j\ne i\).
Integrating the tail lower bound just on \(B_i\) gives
\[
 K(n)-\sum_k |m_k|\ \ge\ (3/40)^2(7/5)/(4\phi_0)
                         >49/10000 .
\]
Thus in both cases \(\sum_k|m_k|\le K_*-49/10000\).
The convex hull of permutations of \((1/2,1/4,1/4)\) contains
the entire mass region, so \(\sum I(p_k)\ge\phi_0+2I(1/4)\).
The gap \(\phi_0+2I(1/4)-K_*+49/10000\) exceeds \(0.00269\).
Finally \(w_k\ge 3/(16\phi_0)\), and every individual
\(I(p_k)-|m_k|\) is nonnegative. This proves (CSP14) in both cases.
All scalar bounds here follow from upper quantile arguments
\(27/40,613/1000,51/1000\) for \(1/4,27/100,12/25\), and
\(431/1000\) for \(1/3\), verified in the checker.

Replacing the overlap-only floor at \(1/4\) by (CSP14) makes
the explicit multiplier in (CSP4) exceed \(0.00332\) at \(9/10\)
and \(0.00482\) at \(19/20\). Positivity of the smoothed perimeter
alone gives no nontrivial upper bound on the measure of the
blended region at either rate. Converting this pointwise
improvement to a bound on the orbit distance still requires a
sharp integrated rounding or direct score-winner estimate.
[Directed fixed-rate comparison](check_three_cell_smoothed_score_penalty.py)


### The uniform floor alone cannot localize at \(9/10\) or \(19/20\)

Write \(E_T\) for the penalty of the regular simplex. Directed
integration of its conditional centroid formula gives
\[
  \int E_T\,d\gamma_2 > \begin{cases}
  25949/10^7,&r=9/10,\\
  12765/10^7,&r=19/20 .
  \end{cases}                                                    \tag{CSP15}
\]
Both bounds exceed \(1/800\).
To verify them, write \(t=|sx|/h\) and use the incoming unit normals
of the two halfplanes defining conditional cell \(i\). Their
dot product is \(1/2\). The conditional Gaussian probability is
\(P=\Phi_2(b,d;1/2)\) with thresholds
\(b=t\cos(\theta-2\pi i/3-\pi/6)\) and
\(d=t\cos(\theta-2\pi i/3+\pi/6)\).
If \(A=\partial_b P,\ B=\partial_d P\), the conditional first
moment is the sum of the two inward normals with coefficients
\(A,B\), by Gaussian integration by parts. Its norm is
\(M=\sqrt{A^2+B^2+AB}\). Thus the label penalty is
\(P(1-P)(1-M/I(P))\). In particular
\[
 A=\phi(b)\Phi\bigl((d-b/2)/(\sqrt3/2)\bigr),\qquad
 B=\phi(d)\Phi\bigl((b-d/2)/(\sqrt3/2)\bigr).
\]

By symmetry and nonnegativity it suffices to integrate on
\(0\le t\le3,\ 0\le\theta\le\pi/3\), with the angle normalized on
this sector. The checker uses 240 radial and 140 angular
intervals. It evaluates \(P\) at the threshold midpoints,
retaining Mehler degrees through 17. Cauchy–Schwarz and the
Bernoulli variance bound \(1/4\) charge the rest by \(2^{-20}\).
Enlarge that probability by \(\phi(0)\) times the sum of the two
threshold radii throughout the threshold rectangle.
Bounds for the two derivatives of \(P(1-P)(1-M/I(P))\) use
\(I'(P)=-\Phi^{-1}(P)\) and the derivatives of the explicit
functions \(A,B\). Subtracting these derivative bounds times the
threshold radii from the midpoint enclosure bounds the entire
rectangle from below. If a valid positive term is unavailable,
use zero. Integrate the resulting lower bounds with exact
Gaussian radial bin masses.

Let \(P_{\min}\) be any universal lower bound on
\(\mathcal P_F(A)\) for partitions with \(S_r(A)\ge S_r(T)\).
Since \(T\) is in this class, \(P_{\min}\le\mathcal P_F(T)\).
Using (CSP1) with just the uniform penalty floor of (CSP14) yields
\[
 \gamma_2\{\min_i u_i\ge1/4\}
 \le800\left(1-S_r(T)-\frac{2h}{s\sqrt\pi}P_{\min}\right).
\]
The right side is at least \(800\int E_T\,d\gamma_2>1\) at both
rates. A sharper absolute lower bound on \(\mathcal P_F\) alone
therefore cannot convert this particular floor into localization.

A different use of the priced regret in (CSP13) retains the
candidate's assignment inside the compact-core test (B17).
Choose fixed linear vectors \(v_i\), prices \(\lambda_i\) and
their corresponding winner \(W\). For any conditional candidate,
the mismatch \(d_B\) to \(W\), component masses \(p_i\) and
centroids \(m_i\) are linear probes of the same assignment.
The proof of (CSP13) gives the convex quadratic row
\[
 \frac{d_B^2}{2C}+\sum_i v_i\cdot m_i-\sum_i\lambda_i p_i
                \le\mathbb E\max_i(v_i\cdot Z-\lambda_i).
\]
The vectors in this row may be chosen independently of the
candidate's gradients. Choosing \(v_i=c_i\) from (CSP6) and
\(\lambda_i=-(s/h)c_i\cdot x\) makes \(W(Z)\) exactly the label
of \(sx+hZ\) in the reference simplex. For
\(D=1_{\{A\ne T\}}\) and
\(g(y)=\max_i c_i\cdot y-c_{A(y)}\cdot y\), the row is
\[
            T_s g(x)\ge\frac{h}{12\phi(0)}[T_sD(x)]^2 .
                                                                  \tag{CSP16}
\]
For a stronger fixed-center row one can use the exact Gaussian
masses of the three near-tie strips in place of \(Ct\).
Integrating the positive part of the mismatch minus their
sum gives a convex function of \(d_B\).
The strict distant comparison in (B17) remains open.
[Directed simplex penalty calculation](check_three_cell_smoothed_simplex_penalty.py)
· [Compact-core comparison](POSITIVE_CORRELATION_CONTINUATION.md#a-finite-test-for-distant-competitors-on-a-correlation-band)


## Exact joint conditional assignment support

Use the vectors \(c_i\) of (CSP6), so that
\(|c_i-c_j|=1\) for distinct labels. At a fixed posterior
center let \(Y=\mu+hZ\), with \(Z\) standard Gaussian and
\(h>0\). Denote the reference label by \(T(Y)\). For a
candidate assignment at that center retain the masses \(p_i\),
the label mismatch \(D\) to \(T\), and the affine regret
\(G=\mathbb E[\max_i c_i\cdot Y-c_{A(Y)}\cdot Y]\).
Define
\[
  F(\lambda,t)=\mathbb E\max_i
            [c_i\cdot Y+\lambda_i+t1_{\{i\ne T(Y)\}}].
\]
The following inequality holds for all centered real prices
\(\lambda\) and every \(t\in\mathbb R\):
\[
       G\ge\lambda\cdot p+tD-F(\lambda,t)+F(0,0).
                                                               \tag{CSP17}
\]
Indeed the candidate label can be substituted in the
maximum. The same applies to fractional assignments by
averaging over labels. All three probes belong to one
posterior assignment.

Write \(b_{ij}=(c_i-c_j)\cdot\mu/h\). For each \(i\) let
\(j,k\) be the two other labels. The derivative in \(t\)
is an explicit bivariate Gaussian integral,
\[
 \partial_t F(\lambda,t)=1-\sum_i\Phi_2\left(
 b_{ij}-\frac{\max(0,t+\lambda_j-\lambda_i)}h,\
 b_{ik}-\frac{\max(0,t+\lambda_k-\lambda_i)}h;\frac12
 \right).                                                      \tag{CSP18}
\]
Every pairwise score tie is Gaussian-null on each of the
three reference sectors. Differentiating the maximum therefore
gives the probability that the updated winner differs from
the reference label. For reference label \(i\) to stay the
winner, each of its two comparison inequalities must hold
for both sets of scores. Keeping the stricter threshold
gives the two positive-part terms in (CSP18).
The correlation \(1/2\) is the inner product of the
same-label unit normals. Integrate in \(t\), splitting at
the finitely many price differences. The starting cost
\(F(\lambda,0)\) uses the ordinary affine winner masses and
their first moments from the two threshold derivatives of
\(\Phi_2\). The conditional gap-only cuts arise at
\(\lambda=0,\ t\ge0\), where (CSP18) is the distribution
function of the gap between the two largest scores.

The supremum of (CSP17) over \(\lambda,t\) is the minimum
regret given \(p,D\). For fractional assignments the feasible
set is weakly compact and convex in \(L^2(\gamma_2)^3\).
Project it onto the linear coordinates \((p,D,G)\) and
extend the minimum to infinity off the feasible \((p,D)\).
This is a closed convex function whose conjugate is
\(F(\lambda,t)-F(0,0)\), by pointwise maximization.
Biconjugacy proves the identity. The same minimum holds for
ordinary assignments. In the nonempty fiber of the optimal
\((p,D,G)\), an extreme point is ordinary. Otherwise choose
two labels both bounded below by some positive constant on a
set of positive measure. Divide the set into more pieces
than there are constraints. A null vector of their moment
integrals gives a bounded nonzero perturbation between the
two labels that preserves the fiber in both directions.
This contradicts extremality.

### The sharp mass bound and a spectral consequence

Let \(p^0\) be the conditional masses of the reference
labels and write \(\phi_0=\phi(0)\). Uniformly in the posterior
center and in the candidate,
\[
                       G\ge \frac{h}{4\phi_0}|p-p^0|^2 .
                                                               \tag{CSP19}
\]
Indeed the covariance of the centered affine Gaussian
scores on \(\mathbf1^\perp\) is \(h^2 I/2\).
For a unit direction \(v\) in that plane, the directional
derivative of the maximum ranges between \(\min_i v_i\)
and \(\max_i v_i\). Differentiating its Gaussian average in
the same direction bounds the Hessian of
\(F(\lambda,0)\) by \(2\phi_0/h\). More explicitly,
integration against the one-dimensional standard Gaussian
derivative bounds that Hessian entry by
\((\sqrt2/h)\phi_0(\max_i v_i-\min_i v_i)\le2\phi_0/h\).
Use the quadratic upper bound for
\(F(\lambda,0)-F(0,0)\), whose linear term is \(p^0\cdot\lambda\),
in (CSP17), and optimize \(\lambda\).
The coefficient is sharp uniformly in the center. Along
a reference ray with \(|\mu|/h\) tending to infinity the
problem tends to the balanced binary comparison of the
incident labels. Along their unit contrast the Hessian
tends to \(2\phi_0/h\). The affine winner assignments for
small prices along that contrast attain the limiting
reciprocal quadratic coefficient.

At positive masses the exact mass-only minimum is also
\(h[I(p^0)+\nabla I(p^0)\cdot(p-p^0)-I(p)]\), where \(I\)
is the Gaussian perimeter profile. To see the identification,
minimize \(F(\lambda,0)-\lambda\cdot p\) on centered prices.
This convex function is coercive for positive \(p_i\), and
the winner masses at a minimizer are \(p\). This winner is
a translate of the reference regular fan because centered
prices are precisely shifts of a planar observation.
Its normalized directional centroid sum equals its
Gaussian perimeter by Gaussian divergence, with the unit
normals \(c_i-c_j\) on the interfaces. The Gaussian
multi-bubble theorem identifies this perimeter with \(I(p)\).
Thus the affine optimum at \(p\) is \(h I(p)+\sum_i(c_i\cdot\mu)p_i\).
Its derivative at \(p^0\) vanishes in the centered plane.
Subtract the optima at \(p,p^0\) to obtain the stated minimum.
[Milman–Neeman, Theorem 1.1 and profile smoothness in Section 11](https://arxiv.org/html/1805.10961v3)

For a balanced planar partition let
\[
 e=1_A-1_T,\qquad
 R_{\rm aff}=\int[\max_i c_i\cdot y-c_{A(y)}\cdot y]\,d\gamma_2(y).
\]
Average (CSP19) over observations with
\(\mu=\sqrt r\,x,\ h=\sqrt{1-r},\ x\sim\gamma_2\).
The mass difference is \(T_{\sqrt r}e(x)\) and the
unconditional law of \(Y\) is \(\gamma_2\). Thus
\[
             \sqrt{1-r}\sum_{m\ge1}r^m W_m(e)
                    \le4\phi_0 R_{\rm aff}\qquad(0<r<1).
                                                               \tag{CSP20}
\]
The degree-zero coefficient vanishes by balance, and
\(W_m\) is the sum of the squared degree-\(m\) Hermite
coefficients over labels. In particular
\(W_m(e)\le4\phi_0\sqrt{2m+1}(1+1/(2m))^m R_{\rm aff}\)
by taking \(r=2m/(2m+1)\) in the single-degree bound.
For a finite head one can use (CSP20) at several trial rates,
with sums over all retained degrees. This gives linear
constraints in the shared transfer spectrum and centroid
regret. A corresponding spectral exclusion requires the
complete conic witness for its stated boxes.
[Signed transfer spectrum](THREE_CELL_SIGNED_CONTACT_TEST.md)


### Testing all reference orientations with the same moment head

The reference in (CSP20) may be any rotation of the simplex.
Let \(a_m,t_m\) denote the candidate and reference Hermite
heads and \(U_\theta\) their spatial rotation. The first
reference moment in label \(i\) is
\(\sqrt3/(2\sqrt{2\pi})\) times the unit bisector. Hence
\[
 4\phi_0 R_{\rm aff}(U_\theta T)
 =\tfrac83\bigl(W_1(T)-\langle a_1,U_\theta t_1\rangle\bigr).
\]
Retaining degrees one and two in (CSP20), for every \(\theta\)
we have
\[
 \begin{split}
 \mathcal B(\theta)={}&
 \sqrt{1-r}\sum_{m=1}^2 r^m\bigl(W_m(A)+W_m(T)\bigr)
       -\tfrac83 W_1(T)\\
 &+\bigl(\tfrac83-2r\sqrt{1-r}\bigr)
                   \langle a_1,U_\theta t_1\rangle
       -2r^2\sqrt{1-r}\langle a_2,U_\theta t_2\rangle
       \le0 .
 \end{split}                                                     \tag{CSP21}
\]
The two pairings are trigonometric polynomials of orders
one and two. The trace component of \(t_2\) vanishes
because each reference cell has constant circular width.
Thus testing additional rotations requires no spatial
integration. One can choose directions with rational sine
and cosine and use interval head bounds. Alternatively a
uniform upper bound \(M>0\) on \(|\mathcal B''|\) gives
\[
        \mathcal B(0)+\mathcal B'(0)^2/(2M)\le0
\]
by evaluating the Taylor lower bound at
\(\theta=\mathcal B'(0)/M\). For example take
\[
 M=\bigl(\tfrac83-2r\sqrt{1-r}\bigr)
                   \sqrt{W_1(A)W_1(T)}
      +8r^2\sqrt{1-r}\sqrt{W_2(A)W_2(T)} .
\]
This test retains the relative orientation of the two
nontrivial heads. The trial rate \(r\) is arbitrary and
need not be a contact correlation.

## Directed broad-band head exclusions

The conditional affine-regret inequality (CSP20) gives, for any
ordinary balanced planar partition \(A\), any rotation \(\theta\) of
the reference simplex, and any \(0<q<1\),
\[
 \sqrt{1-q}\,[q W_1(f-t^\theta)+q^2 W_2(f-t^\theta)]
 \le 4\phi(0)R_{\mathrm{aff}}^\theta(A).
\]
Here \(R_{\mathrm{aff}}^\theta(A)=\int\sum_i(c_i^\theta\cdot y)
(t_i^\theta-f_i)\,d\gamma_2(y)\), with \(c_i^\theta\) the rotated
unit sector bisector divided by \(\sqrt3\). Higher Hermite degrees
are dropped because their weights are nonnegative. The smoothing
probe \(q\) is independent of the contact rate.

Let \(a_m\) be the actual Hermite head in degree \(m=1,2\), and
\(h_m^\theta\) the corresponding rotated simplex head. Its first
moment is \(m_i^T=\kappa u_i\) with
\(\kappa=\sqrt3/(2\sqrt{2\pi})\) and \(u_i\) the unit bisector.
Consequently \(c_i=(2\sqrt{2\pi}/3)m_i^T\) and
\[
 4\phi(0)R_{\mathrm{aff}}^\theta(A)
 =\tfrac83\bigl(\|h_1^\theta\|^2-\langle a_1,h_1^\theta\rangle\bigr).
\]
For \(k_1=q\sqrt{1-q}\) and \(k_2=q^2\sqrt{1-q}\), define the
necessary head quadratic
\[
 F_{q,\theta}(x)=
   k_1\|a_1-h_1^\theta\|^2+
   k_2\|a_2-h_2^\theta\|^2-
   \tfrac83\bigl(\|h_1^\theta\|^2-\langle a_1,h_1^\theta\rangle\bigr)
 \le0 .
\]
In the stored coordinates \(x=(a,b,d,u_1,u_2,u_3,v_1,v_2,v_3)\),
the linear moment map represents label one by
\((a,b,u_1,u_2,u_3)\), label two by
\(((\sqrt3b-a)/2,(\sqrt3d-b)/2,v_1,v_2,v_3)\), and label three by
minus their sum. Thus the quadratic part of \(F_{q,\theta}\) is
\[
  \tfrac32 k_1(a^2+2b^2+d^2)
       +2k_2\sum_{j=1}^3(u_j^2+u_jv_j+v_j^2).
\]
It is convex and independent of \(\theta\). The rotation acts on
the degree-two Hermite features
\(((y_1^2-1)/\sqrt2,y_1y_2,(y_2^2-1)/\sqrt2)\).
For the stored rational \(s=\tan(\theta/2)\), both
\(\cos\theta=(1-s^2)/(1+s^2)\) and
\(\sin\theta=2s/(1+s^2)\) are exact.

For any dyadic proposal \(x_0\), convexity gives the box bound
\[
 F_{q,\theta}(x)\ge
 F_{q,\theta}(x_0)+
 \sum_{j=1}^9\min\{\partial_jF_{q,\theta}(x_0)(\ell_j-x_{0j}),
                     \partial_jF_{q,\theta}(x_0)(u_j-x_{0j})\}.
\]
The checker uses Arb to evaluate the right-hand side from directed
lower endpoints on the exact original-root box. A strictly positive
bound excludes any actual partition head in that box at every
correlation. Floating-point minimization of the separable quadratic
proposes \(x_0\). The replay uses the stored dyadic proposal and
validates the supporting tangent directly.

The scan starts from all 2,516 original-root representative boxes
on \([79/100,91/100]\), tries eleven rational smoothing parameters
with the aligned reference first, and then sixteen rational
half-angle tangents from \(\pm1/128\) through \(\pm1/4\). It records
six aligned geometric exclusions with minimum directed violation
greater than \(0.00016972\). There is one overlap with the 45
previously certified broad parents. In total five new entire
original-root boxes close, leaving 2,466 representatives on this
band. The tested rotations produced no additional witnesses.
Archive hashes fix the original root and the two earlier broad
overlays used for deduplication.

Replay the retained tangent witnesses from the repository root:

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_affine_regret_head.py --verify

The earlier broad exclusion overlays come from the broad profile of
the shared-head subtree receipt and from the high centroid LP receipt.
Their union is used for deduplication. The new witnesses do not
depend on the validity of any earlier exclusion in these overlays.

[Checker](check_three_cell_affine_regret_head.py) ·
[Directed receipt](three_cell_affine_regret_head_verification.json.xz)
