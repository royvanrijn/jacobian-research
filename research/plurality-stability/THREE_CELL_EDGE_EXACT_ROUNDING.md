# Two exact score-rounding laws for three Gaussian cells

The three binary-edge marginals in the
[tripod coarea inequality (TR1)–(TR2)](THREE_CELL_LEVEL_SET_CHAIN.md#a-rounding-form-with-exact-edges)
can be realized simultaneously by probability densities on the
score simplex. One density also gives a strictly favorable
perimeter correction on the part of the near-binary region where
the two largest scores are comparable. Both give an explicit
average bound on the number of relabelled points.

Write \(k=\sqrt{\pi/2}\), \(I(u)=\phi(\Phi^{-1}(u))\), and use the even
probability density
\[
 w(v)=\frac{k(1-|v|)}{4 I((1+|v|)/2)},\qquad -1<v<1.
\]
Let \(c=(1/3,1/3,1/3)\), and let \(q_{(1)}\ge q_{(2)}\ge q_{(3)}\)
be the ordered components of \(q\) in the simplex. The densities are
relative to \(dq_1\,dq_2\). Put \(t_-(q)=1-3q_{(3)}\) and
\(t_+(q)=3q_{(1)}-1\). With \(w'\) the derivative on \((0,1)\), they are
\[
\begin{aligned}
 \psi_0(q)&=-2w'(t_-(q)),\
 \psi_1(q)&=-2\,1_{\{q_{(2)}<1/3\}}
       \big[w'(t_-(q))+1_{\{q_{(1)}<2/3\}}w'(t_+(q))\big].
\end{aligned}                                                     \tag{ER1}
\]
The endpoints of the \(\tau\)-interval and the conditions
\(q_{(2)}=1/3\), \(q_{(1)}=2/3\) delimit the formula. Their
intersections with each pair-difference slice are finite.
Use the sorted-coordinate formula even when two coordinates tie.

## Uniform differences on the triangle boundary

Draw \(X\) uniformly from \((0,1/2)\). The threshold centre
\(Q^0\) is a uniform random permutation of \((1-X,X,0)\).
This is uniform along each of the three edges, with a uniform
choice of edge. Conditional on the absent coordinate, \(Q^0_a-Q^0_b\)
is uniform on one of \([-1,1]\), \([0,1]\) and \([-1,0]\).
These three laws have mixture uniform on \([-1,1]\).

For a second threshold centre \(Q^1\), keep the same prescription
when \(X\le1/3\). When \(X>1/3\), permute
\((2/3,\,2/3-X,\,X-1/3)\). The substitution interchanges the two
consecutive gaps of the sorted triple and preserves the multiset
of its three absolute differences. Thus after uniform permutation
each signed pair difference is still uniform on \([-1,1]\).
The median coordinate of \(Q^1\) is at most \(1/3\) in both cases.

For \(v=2\Phi(z)-1\), \(z\ge0\), the Mills ratio gives
\[
 w(v)=\frac k2\frac{\overline\Phi(z)}{\phi(z)}
      =\frac k2\int_0^\infty e^{-zu-u^2/2}\,du.
\]
It follows that \(w\) decreases on \([0,1)\), tends to zero at \(1\),
and has \(w(0)=\pi/4\). Also
\(\int_0^1 w(v)\,dv=k\int_0^\infty\overline\Phi(z)\,dz=1/2\).
Draw \(\tau\in(0,1)\), independently of \(Q^j\), with density
\(-2\tau w'(\tau)\), of total mass one by integration by parts.
For \(q=c+\tau(Q^j-c)\) each pair difference conditional on \(\tau\)
is uniform on \([-\tau,\tau]\). Its unconditional density is
\(\int_{|v|}^1 -w'(t)\,dt=w(v)\). This proves the exact marginals.

In sorted coordinates the map from \((X,\tau)\) to the two
independent coordinates of \(q\) has absolute determinant \(\tau/3\)
on each of the two straight segments. For a fixed label ordering,
the input density is \((-2\tau w'(\tau))\,2/6\).
On the boundary segment \(\tau=t_-(q)\). Restricting that segment
to \(X<1/3\) is equivalent to \(q_{(2)}<1/3\).
On the inward segment \(\tau=t_+(q)\), and its image is the region
\(q_{(2)}<1/3,\ q_{(1)}<2/3\). This gives (ER1), adding both inverse
branches where they coexist. In particular both densities are
integrable even at the singularities.

## Favorable perimeter correction near a binary tie

For the inward construction, let \(p_1\ge p_2\ge p_3=m\) denote
the ordered noisy scores, and suppose \(p_2\ge1/3+m\). In the
line slice for \(\tilde\psi_{i3}(p)\), \(i\in\{1,2\}\), the two
conditions \(q_i-q_3=p_i-m\ge1/3\) and \(q_j\ge p_j\ge1/3\)
hold, where \(j\) is the remaining index. The median of \(q\)
is therefore at least \(1/3\), so the slice contributes zero.
The exceptional equality values of the slice parameter have
length zero. For the other pair \(\tilde\psi_{12}(p)\le w(p_1-p_2)\)
by the full marginal. One may use the pointwise marginal here:
for a nonzero difference the finitely many breakpoints of the
piecewise affine boundary map affect a null subset of \(\tau\).
At difference zero the two terms in \(\psi_1\) integrate to
\(2w(0)/3\) and \(w(0)/3\) along the positive slice.

If \(d=p_1-p_2\), the concavity and symmetry of \(I\) give
\(I(p_1)+I(p_2)\le2I((1+d)/2)\). Indeed the sum with arguments
\((1-m\pm d)/2\) is concave and even in the common shift \(-m/2\).
Consequently the correction in TR1 obeys
\[
 D_{\psi_1}(p)
 \le 2I((1+d)/2)w(d)-k(1-p_1)
 =-k m/2\qquad (p_2\ge1/3+m).                                    \tag{ER2}
\]
The sharp binary-edge coefficient therefore persists, with a
nonpositive error, on this explicit subset of the score simplex.

The inward construction still has a positive correction at
\(p=(1/2,1/4,1/4)\). Direct integration of (ER1) gives
\[
 \tilde\psi_{12}=\tilde\psi_{13}
     =\tfrac23[w(1/4)-w(1/2)]+w(3/4),\qquad
 \tilde\psi_{23}=\tfrac23 w(1/4)+\tfrac13 w(1/2).
\]
For the first formula the median condition permits
\(q_3\in[1/4,1/3]\cup[7/12,3/4]\).
For the second it permits the whole interval \(q_1\in[1/2,1]\).
Both use the extra \(t_+\) term only where \(q_{(1)}<2/3\).
The bounds \(I(1/2)>.39\), \(I(1/4)>.30\), \(k<1.26\), and
\[
 w(v)\ge\frac{\pi(1-v)}4\left(1+\frac{\pi v^2}4\right)
\]
give \(D_{\psi_1}(p)>1/20\). For the bound on \(I(1/4)\), integrate
\(\phi(t)\ge\phi(0)(1-t^2/2)\) to \(t=.7\), obtaining
\(\Phi(.7)>3/4\), and use \(\phi(.7)>.30\). The bound on \(w\)
uses \(z\ge v/(2\phi(0))\) in its defining ratio.
The expected perimeter correction thus still needs information
on scores beyond the mass deficit \((1-2p_{\max})_+\).

## Average proximity to the original partition

Let \(A\) be any measurable three-cell partition with score vector
\(F_i=T_r 1_{A_i}\), and use the original label \(\ell=\ell(x)\)
at \(x\). Write \(C(v)=\int_v^1 w(s)\,ds\) for \(-1\le v\le1\).
Every threshold law with the three pairwise marginals \(w\) satisfies
\[
 \mathbb P_q(A^q(x)\ne A(x))
 \le\min\left(1,\sum_{j\ne\ell} C(F_\ell(x)-F_j(x))\right).
\]
Indeed a change to label \(j\) requires \(q_\ell-q_j\ge F_\ell-F_j\).
Let \(u=F_\ell(x)\). For \(u\le1/3\) the trivial bound is at most
\(3(1-u)/2\). For \(u\ge1/3\) the sum of the two gap arguments is
\(3u-1\ge0\). With the sum fixed, the tail sum is largest when
the two arguments are \(2u-1\) and \(u\). To see this, vary the
smaller argument \(v\) with the larger equal to \(3u-1-v\).
Then \(|v|\le|3u-1-v|\), so the derivative of the sum is nonpositive
by the decrease of \(w\) in absolute argument.

If \(u\ge1/2\), use \(C(s)\le(1-s)/2\) for \(s\ge0\), which follows
by comparing the mean of the decreasing density on \([s,1]\)
with its mean \(1/2\) on \([0,1]\). For \(1/3\le u\le1/2\) the function
\[
 C(2u-1)+C(u)-3(1-u)/2
\]
vanishes at \(1/3\) by evenness and has negative derivative.
In fact \(2w(1-2u)+w(u)\ge2w(1/3)+w(1/2)>3/2\) by the displayed
elementary lower bound on \(w\). Thus in every case the pointwise
change probability is at most \(3(1-F_\ell(x))/2\).
Integrating gives
\[
 \mathbb E_q\,\gamma(A^q\ne A)\le \tfrac32(1-S_r(A)),\qquad
 \mathbb E_q\sum_i|\gamma(A^q_i)-\gamma(A_i)|\le 3(1-S_r(A)).
                                                                    \tag{ER3}
\]
The second inequality uses the two changed cell indicators at any
disagreement point. ## Select and balance a single rounding

Let \(A\) be a balanced planar maximizer at \(r=\cos\theta>0\), and
take either law (ER1). Set
\[
 L=\frac r{\sqrt{1-r^2}}\int(D_\psi(F))_+\,d\gamma,\qquad
 \epsilon=L+\frac{99}{\pi}\theta .
\]
There is a threshold partition \(B=A^q\) with
\[
                 \gamma(B\ne A)\le\epsilon,\qquad
                 \mathcal P_\gamma(B)\le\mathcal P_\gamma(T)+\epsilon .
                                                                    \tag{ER4}
\]
If also \(\gamma(A\ne T)\le.009\) in a common frame and
\(\epsilon\le.0005\), an explicit two-parameter compactly supported
deformation of \(B\) gives a balanced partition \(B_*\) with
\[
 \gamma(B_*\ne A)\le15\epsilon,\qquad
 \mathcal P_\gamma(B_*)\le\mathcal P_\gamma(T)+43\epsilon .          \tag{ER5}
\]
For near-one use, an \(O(\theta)\) bound on \(L\) would therefore
give an \(O(\theta)\) balanced entrance whenever \(A\) has the
stated coarse proximity. This result compares a repaired
partition to \(T\). The excess-crossing route concerns the
perimeter of \(A\) itself.

### A lower perimeter bound for the selection

Write \(\boldsymbol m\) for the three Gaussian masses of any planar
partition \(B\). The Gaussian multi-bubble theorem gives
\[
 \mathcal P_\gamma(B)\ge\mathcal P_\gamma(T)
                         -30\|\boldsymbol m-c\|_2.                \tag{ER6}
\]
For \(\|\boldsymbol m-c\|_2\ge .02\) use \(\mathcal P_\gamma(T)<.6\)
and nonnegativity. Otherwise use the minimizing translated simplex
at those masses. Here are bounds for its translation. The mass
map of \(T+b\) has derivative at the origin given by the three
negative centroids. Its two singular values are \(3/(4\sqrt\pi)>.42\):
each centroid is the sector bisector times
\(\sqrt3/(2\sqrt{2\pi})\), and the sum of the three bisector dyads
is \(3I_2/2\). The second derivative of the mass map, in two unit
directions \(u,v\), has vector norm at most
\(\mathbb E|(u\cdot X)(v\cdot X)-u\cdot v|\le\sqrt2\), by the
Gaussian density derivative and Cauchy–Schwarz. This bound holds
at all translations, since the translated cells still partition
the plane. The inverse of the linearization followed by the
quadratic remainder is a contraction on \(|b|\le .1\):
its Lipschitz constant is at most \(.1\sqrt2/.42\), and its
maximal norm there is at most \((.02+.1^2\sqrt2/2)/.42<.1\).
Thus the mass constraint has a solution with
\(|b|\le \|\boldsymbol m-c\|_2/(.42-.05\sqrt2)<3\|\boldsymbol m-c\|_2\).

Each translated interface ray in tangent direction \(e\) and
normal \(n\) has perimeter \(\phi(b\cdot n)\overline\Phi(b\cdot e)\).
On \(|b|\le .1\) its gradient norm is at most
\(.1\phi(0)+\phi(0)^2<.21\), so the total perimeter changes by at
most \(.63|b|\). The Gaussian multi-bubble theorem compares \(B\)
to precisely this model simplicial cluster with the prescribed
masses. This proves (ER6).
[Milman–Neeman, Gaussian multi-bubble theorem, Theorem 1.1](https://arxiv.org/abs/1805.10961).

Let \(d_q=\gamma(A^q\ne A)\). Balance of \(A\) gives
\(\|\boldsymbol m(A^q)-c\|_2\le\sqrt2\,d_q\). Thus (ER6) implies
\(\mathcal P_\gamma(A^q)+44d_q\ge\mathcal P_\gamma(T)+d_q\).
By the crossing budget (EC1),
\(1-S_r(A)\le 1-S_r(T)\le3\theta/(2\pi)\).
The coarea inequality (TR1), \(\theta/\tan\theta\le1\), and (ER3)
therefore give
\[
 \mathbb E_q[\mathcal P_\gamma(A^q)+44d_q]
 \le\mathcal P_\gamma(T)+L+44\cdot\frac{9\theta}{4\pi}.
\]
Select one \(q\) attaining at most this expectation. The lower
bound just proved controls its disagreement, and the nonnegative
penalty controls its perimeter, giving (ER4).
[Crossing and coarea bounds](THREE_CELL_LEVEL_SET_CHAIN.md).

### A compact balance repair

Put \(\chi(x)=\min(1,(4-|x|)_+)\) and
\(\Phi_v(x)=x+\chi(x)v\). This is a bi-Lipschitz bijection for
\(|v|<1\), with inverse obtained by contraction. The mass map of
\(\Phi_v(B)\) is obtained by integrating
\[
 G_v(x)=e^{-\chi x\cdot v-\chi^2 |v|^2/2}(1+\nabla\chi\cdot v)
\]
on the three cells. This is the change-of-variables formula for
the rank-one derivative perturbation \(v\otimes\nabla\chi\).
At \(v=0\) the derivative is the vector operator obtained by
integrating \(\nabla\chi-\chi x\) on the cells. Relative to the
centroid operator of \(T\) its norm error is bounded by
\[
 \mathbb E[(1+|X|)1_{\{|X|>3\}}]+5\sqrt2\,\gamma(B\ne T)
 \le(13/3)e^{-9/2}+5\sqrt2\,\gamma(B\ne T).
\]
The first term removes the cutoff at \(T\), using the planar
Rayleigh tail. The second uses the two changed labels, and
\(|\nabla\chi-\chi x|\le5\). For (ER5), (ER4) gives
\(\gamma(B\ne T)<.01\), so the derivative has both singular values
above \(.29\). For \(|v|\le.01\) the norm of the second derivative
is less than \(27\). Indeed \(|\chi x|\le4\), \(|\nabla\chi|\le1\),
and differentiation of \(G_v\) bounds each mixed unit-direction
second derivative by
\(e^{.04}[(4.01^2+1)1.01+2\cdot4.01]<27\).
The cell integrals have vector norm at most the integral of the
absolute density derivative.

With \(d=\gamma(B\ne A)\le .0005\), the mass correction is at most
\(\sqrt2 d\). The same contraction proof on \(|v|\le .005\) applies:
its Lipschitz constant is at most \(27\cdot.005/.29<1\), and it
maps that ball to itself since
\((\sqrt2\cdot.0005+27\cdot.005^2/2)/.29<.005\).
The solution satisfies
\(|v|\le\sqrt2 d/(.29-27\cdot.005/2)<7d\).

The length Jacobian is at most \(1+|v|\) and the Gaussian
density ratio is at most \(e^{4|v|}\). Hence the perimeter increases
by a factor at most \(e^{5|v|}\le1+6|v|\).
Along \(s\mapsto\Phi_{sv}\), \(0\le s\le1\), the speed stays below
\(|v|\). The BV transport inequality gives
\(\gamma(\Phi_v(B)\ne B)\le |v|e^{5|v|}\mathcal P_\gamma(B)\):
integrate the magnitude of the boundary normal velocity on that
path, counting each interface once. This follows from the area
formula on the moving reduced boundaries, or by smooth BV
approximation of the cell indicators and transport of their
Gaussian variations. Since \(\mathcal P_\gamma(B)<1\), these
two bounds and \(|v|<7d\) give (ER5).

The open quantitative input is now the integrated positive
correction \(L\) for maximizers, or a stronger joint bound on the
score gradients in its place. The point estimate after (ER2)
shows that a bound on the nonmajority score mass alone does not
directly control \(L\) for this design.
The separate [rank rounding](THREE_CELL_RANK_ROUNDING.md) charges
only the majority shortfall and gives the linear balanced
approximation under a two-step budget. It does not estimate
\(L\) for the random tripods here.
