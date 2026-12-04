# Borell dissipation with two Gaussian correlations

Let \(f_i=1_{A_i}\) be the labels of one Gaussian partition,
all with mass \(1/3\), and fix \(0<\rho<1\).
Write \(I(p)=\phi(\Phi^{-1}(p))\), where \(\phi,\Phi\)
are the scalar Gaussian density and distribution.
Let \(J_r(p,q)\) be the joint lower-tail probability at
correlation \(r\) and quantile thresholds \(\Phi^{-1}(p)\),
\(\Phi^{-1}(q)\). Write \(k_r(v,w)\) for its bivariate
Gaussian density at those thresholds.

## An exact family of full-history comparisons

Let \(P_s=T_{e^{-s}}\), \(t=e^{-2s}\), \(u_i=P_s f_i\),
\(v_i=\Phi^{-1}(u_i)\), and \(a_i=\nabla v_i\).
Take any observation correlation \(\lambda\in[\rho,1]\).
On \(0<t\le\rho/\lambda\) use the residual correlation
\[
 r=\frac{\rho-\lambda t}{1-t}.
\]
For \(\lambda=\rho\) use \(r=\rho\), including the limiting
initial time. The shared label functional is
\[
 \mathcal B_A(s)=\mathbb E_\lambda\sum_i
                  J_r(u_i(X),u_i(Y)).
\]
For \(\lambda=1\) set \(X=Y\).
Its initial value is \(S_\rho(A)\) and its final value is
\(3J_\rho(1/3,1/3)\). In fact if \(\lambda>\rho\) the
initial \(r=0\) reduces each term to the product of the
two smoothed probabilities, whose effective correlation
is \(t\lambda=\rho\). If \(\lambda=\rho\) the initial
smoothed indicators converge to the ordinary indicators.
At infinity the probabilities converge to their common
ordinary masses.

The exact derivative is
\[
 \frac{d}{ds}\mathcal B_A(s)
 =\mathbb E_\lambda\sum_i k_r(v_i(X),v_i(Y))
 \left[\lambda|a_i(X)-a_i(Y)|^2+
   (\lambda-r)\left(\frac{2t}{1-t}
                         -|a_i(X)|^2-|a_i(Y)|^2\right)\right].
                                                                  \tag{BR1}
\]
The two bracketed terms are nonnegative, since
\(\lambda\ge r\) and \(|a_i|^2\le t/(1-t)\).
This preserves the same observation points and all label
gradients. In particular \(\sum_i I(u_i)a_i=0\) at each
observation. Integrating (BR1) gives an exact representation
of the same total deficit for every choice of \(\lambda\).

For the calculation, use
[the joint derivative (BS1)](THREE_CELL_JOINT_BORELL_STACKING.md)
with observation correlation \(\lambda\).
The bivariate Gaussian heat equation gives \(\partial_r J_r=k_r\).
Add \(r'=2t(\lambda-r)/(1-t)\) and regroup.
The normalized gradient bound is the sharp scalar
centroid bound on the Gaussian conditional fiber of mass
\(u_i(x)\): its centroid norm is at most \(I(u_i(x))\)
by one-dimensional threshold rearrangement.
For integration by parts one can first clip
\(u_i\) affinely to \([\epsilon,1-\epsilon]\).
Concavity of \(I\) preserves the normalized gradient
bound in this approximation. On compact interior time
intervals the \(k_r\) and the normalized derivatives in
(BR1) admit uniform bounds. This justifies the limit in
the integrated identity and also the limit \(\lambda\uparrow1\).
Monotonicity then supplies the improper endpoint integral.

The fixed-correlation case of (BR1) is the
[Mossel–Neeman semigroup dissipation, Lemma 2.2](https://arxiv.org/html/1210.4126).
The single-observation case \(\lambda=1\) is the
conditional-centroid time change in
[Eldan's stochastic proof](https://arxiv.org/abs/1307.2781),
here with one common conditional partition for all three labels.

## The single-observation formula and a strict reversal

In the case \(\lambda=1\), let \(U\) have law \(N(0,tI)\),
and let \(p_i,b_i\) be the mass and centroid of
\((A_i-U)/\sqrt{1-t}\). Set \(q_i=\Phi^{-1}(p_i)\).
The term \(|a_i(X)-a_i(Y)|^2\) disappears. Since
\[
 \frac{k_r(q,q)}{I(\Phi(q))^2}
                   =\frac{\exp(rq^2/(1+r))}{\sqrt{1-r^2}},
\]
(BR1) becomes
\[
 3J_\rho(1/3,1/3)-S_\rho(A)
 =(1-\rho)\int_0^\rho
   \frac{\mathcal D_{\rho,t}(A)}{(1-t)^2}\,dt,\qquad
 \mathcal D_{\rho,t}(A)
  =\mathbb E_U\sum_i
     \frac{\exp(rq_i^2/(1+r))}{\sqrt{1-r^2}}
                 \big[I(p_i)^2-|b_i|^2\big].                \tag{BR2}
\]
At \(t=0\) the integrand orders balanced partitions by
their ordinary first Hermite energy. At the other
endpoint this order can reverse. Specifically, let \(B\)
be the balanced consecutive three slabs with edges
\(\pm a\), where \(a=\Phi^{-1}(2/3)>2/5\). For every
\(997/1000\le \rho<1\), at \(t=\rho\),
\[
                   \mathcal D_{\rho,\rho}(B)
                         <\mathcal D_{\rho,\rho}(T).         \tag{BR3}
\]
The strict inequality persists for \(t<\rho\) sufficiently
close to \(\rho\). The radial kernel weights at \(t=\rho\)
are one, since \(r=0\).

To prove (BR3), put \(d=1-\rho\) and \(\sigma=\sqrt d\).
The conditional outer slabs are halfspaces, with zero
centroid deficit. The middle slab is a conditional
interval. For any observation, compare it to a halfspace
with the nearer edge and delete the farther tail.
The deleted mass and centroid magnitude are bounded by
\(\Phi(-a/\sigma)\) and \(\phi(a/\sigma)\).
The function \(I^2\) is \(1/2\)-Lipschitz because
\((I(p)^2)'=-2\Phi^{-1}(p)I(p)\).
All conditional centroids have norm at most
\(1/\sqrt{2\pi}\). Thus the middle deficit is at most
\(2\exp(-2/(25d))\), using
\(\Phi(-a/\sigma)\le\phi(a/\sigma)\) for \(a/\sigma\ge1\).

At the centered simplex each cell's deficit at \(U=0\)
exceeds \(1/100\), since
\(|b_i|^2=3/(8\pi)\) and \(\Phi^{-1}(1/3)>-11/25\).
If \(D\) is any cell and \(x\) is its conditional
translation, the mass and centroid are
\(\mathbb E1_D(x+Z)\) and \(\mathbb E Z1_D(x+Z)\).
Their Lipschitz constants are at most \(1\) and \(\sqrt2\).
Differentiate the Gaussian density, then bound a
directional derivative of the centroid by
\(\mathbb E| (u\cdot Z)(v\cdot Z)-u\cdot v |
 \le\sqrt{1+(u\cdot v)^2}\) for unit \(u,v\).
It follows that \(I(p_i)^2-|b_i|^2\) is \(2\)-Lipschitz
in the standardized translation.
On \(|U|\le\sigma/500\) all three deficits therefore
exceed \(3/500\). The observation has two active
dimensions and this disk has probability at least
\(d/(4\cdot500^2)\).
The simplex deficit is thus greater than
\( (9/500)d/(4\cdot500^2) \).
At \(d=3/1000\) this linear lower bound dominates the
exponential upper bound for the slabs. The domination
strengthens as \(d\) decreases because
\(\exp(-2/(25d))/d\) is increasing on \(0<d\le3/1000\).
Continuity of the integral near \(t=\rho\) follows from
the conditional formulas and the bounded density form
in (BR1).

[Directed scalar checks for (BR3)](check_three_cell_borell_reveal_reversal.py)

## Pointwise optimization at the exact posterior masses

At the same posterior masses \(p_i\), minimizing (BR2)'s
conditional cost is equivalent to maximizing the weighted
centroid energy \(\sum_i\omega_i|b_i|^2\) with
\(\omega_i=\exp(c\Phi^{-1}(p_i)^2)\),
\(c=r/(1+r)\in[0,1/2)\).
Even these precise mass-dependent weights allow improvement
over the translated reference simplex at every sufficiently
small nonzero translation, uniformly over \(c\).

Use \(H=\mathbf1^\perp\subset\mathbb R^3\) and consider \(T+z\)
with \(z\in H\). Let \(L_{ij}(z)\) denote the Gaussian length
of its shared ray. Integrating the Gaussian density derivative
over the cells gives
\[
 b_i=\sum_{j\ne i} L_{ij}(z)(e_i-e_j)/\sqrt2.
\]
At an optimizer with fixed masses, a transfer of equal small
mass on either side of the \(ij\) ray forces
\((\omega_i b_i-\omega_j b_j)\cdot x\) to be constant along
that ray. Otherwise transferring toward the higher score
improves the linear term in the centroid energy and the
quadratic correction is nonnegative. For the third label
\(k\), constancy is \(\omega_i L_{ik}=\omega_j L_{jk}\).
All such identities hold exactly when
\(\omega_i\) are proportional to the three opposite ray
lengths \(L_{jk}\). This characterizes the necessary
first-order weighting of a translated triple.

At \(z=0\), the common ray length is \(1/(2\sqrt{2\pi})\).
The tangent of ray \(jk\) is
\((e_j+e_k-2e_i)/\sqrt6\).
Differentiating its translated Gaussian length gives
\[
 \begin{split}
 \log L_{jk}(z)-\log L_{jk}(0)&=\sqrt{3/\pi}\,z_i+O(|z|^2),\\
 p_i(z)-1/3&=-3z_i/(4\sqrt\pi)+O(|z|^2),\\
 \log\omega_i(z)-\log\omega_i(0)&=
       -\frac{3c\Phi^{-1}(1/3)}{2\sqrt\pi I(1/3)}\,z_i
                                                 +O(|z|^2).
 \end{split}
\]
The last remainder is uniform in \(c\).
The coefficient in the first line exceeds \(9/10\).
The coefficient in the last lies below \(3/4\), using
\(|\Phi^{-1}(1/3)|<1/2\) and \(I(1/3)>1/3\).
A centered nonzero \(z\) has
\(\max_{i,j}|z_i-z_j|\ge |z|/\sqrt3\).
Hence for sufficiently small nonzero \(z\) the ratios
\(\omega_i/L_{jk}\) cannot all coincide.
The equal-mass transfer argument gives a strictly smaller
conditional cost for the weighted centroid comparison.
A proof of the integrated comparison must restrict how the
conditional improvements can arise from one fixed endpoint.
[Exact posterior-mass compatibility](GAUSSIAN_POSTERIOR_PARTITION_COMPATIBILITY.md)

## Numerical screen

The polar series pilot computes the single-observation
integrands for actual circular partitions, using normalized
Gaussian radial weights and the exact angular heat kernel
truncated in Fourier degree. It also integrates the
conditional slab formula directly in one dimension.
At \(\rho=.90\), the \(.03(t^2-9t/2+3)\) rotation of
circular slices gives an observed excess over the reference
integrand of about .00637 at reveal variance \(1/4\) and
.00032 at reveal variance .90, where the \(t\) in the
rotation polynomial is the squared polar radius divided by two.
The three slabs have observed excess .01080 at reveal
variance .90. A high-smoothing-output test near reveal
variance .98 triggers the Fourier truncation guard.
The directed reversal (BR3) supplies the close-to-one sign
without relying on that quadrature.
The integral in (BR2) remains the comparison needed for
simplex optimality.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_borell_reveal.py
~~~
