# Gaussian agreement at the many-sample small-noise scale

For fixed \(d\) and \(k\), let \(A=(A_1,\ldots,A_k)\) be a measurable partition of standard Gaussian space. Write \(M_{m,\rho}(A)\) for the probability that \(m\) Gaussian observations with cross covariance \(\rho I_d\) all receive the same label. The relevant length when the number of observations grows and their correlation approaches one is \(\sqrt{2(1-\rho)\log m}\). If this length tends to \(r>0\), agreement selects the part of each cell whose entire radius-\(r\) neighbourhood belongs to that cell up to null sets.

This joint limit starts from the common-latent representation in the [fixed-correlation agreement proof](MULTI_SAMPLE_SIMPLEX_COUNTEREXAMPLE.md). Its small-\(r\) endpoint uses the Gaussian perimeter comparison underlying the [two-observation PIS localization](THREE_CELL_NEAR_ONE.md#compactness-and-the-sharp-perimeter-lower-bound). Its large-\(r\) endpoint uses the halfspace bound and the three-set separation argument from the many-sample proof.

## A1. Agreement converges to the Gaussian mass of the eroded cells

Fix a finite dimension and a finite partition with all cell masses strictly between zero and one. For each label let \(F_i\) be the closed support of Lebesgue measure restricted to \(A_i^c\). Set
\[
 d_i(x)=\operatorname{dist}(x,F_i),\qquad
 E_r(A)=\sum_i\gamma_d\{x:d_i(x)>r\}.
\]
Thus \(d_i(x)\) is the radius of the largest open ball around \(x\) contained almost everywhere in \(A_i\). Gaussian and Lebesgue null sets agree. In particular these definitions depend only on the cells modulo null sets.

Suppose \(m_n\to\infty\), \(\rho_n\to1\), and \((1-\rho_n)\log m_n\to r^2/2\) for \(r>0\). Write \(s_n=\sqrt{\rho_n}\), \(\sigma_n=\sqrt{1-\rho_n}\) and \(Y_j=s_n X+\sigma_n Z_j\), with \(X\) and the \(Z_j\) independent standard Gaussians. The contribution of cell \(i\) is the expectation of \(p_{i,n}(X)^{m_n}\), where \(p_{i,n}(x)=\Pr(s_nx+\sigma_n Z_1\in A_i)\). For every fixed \(x\),
\[
 \lim_{n\to\infty}\sigma_n^2\log(1-p_{i,n}(x))=-\tfrac12 d_i(x)^2. \tag{1}
\]
For \(d_i(x)>0\), hitting \(A_i^c\) requires a Gaussian displacement of length at least \(d_i(x)-|1-s_n||x|\), up to a null set. The radial Gaussian tail gives the upper bound in (1). When \(d_i(x)=0\), the logarithm is at most zero. For any \(a>d_i(x)\), the ball \(B(x,a)\) intersects \(A_i^c\) in a set of positive Lebesgue measure by the definition of support. The Gaussian kernel there is bounded below by
\[
 (2\pi\sigma_n^2)^{-d/2}
 \exp\!\left(-\frac{(a+|1-s_n||x|)^2}{2\sigma_n^2}\right).
\]
Integrating on that fixed set and sending \(a\downarrow d_i(x)\) proves (1).

For a nonempty closed \(F\), each positive level \(r\) of \(\operatorname{dist}(\cdot,F)\) is Lebesgue null. At a point \(x\) of this level, choose a nearest \(y\in F\). Inside \(B(x,\epsilon)\), the ball of radius \(\epsilon/4\) centered a distance \(\epsilon/2\) towards \(y\) has distances strictly below \(r\), for \(0<\epsilon<r\). The level set therefore has no Lebesgue density points. Equation (1) now implies \(m_n(1-p_{i,n}(x))\to0\) for \(d_i(x)>r\) and \(m_n(1-p_{i,n}(x))\to\infty\) for \(d_i(x)<r\). Dominated convergence gives the separate one-cell limits and
\[
 \lim_{n\to\infty}M_{m_n,\rho_n}(A)=E_r(A).
\]

## A2. Optimization commutes with the limit in fixed dimension

Fix positive prescribed masses \(p_i\) summing to one and \(k\ge2\). Under the hypotheses of A1 the limit of the optimal agreement values is \(\max_A E_r(A)\), with \(A\) ranging over partitions of those masses in the fixed dimension \(d\). This maximum exists for every \(r>0\).

For the upper bound take moving partitions \(A^{(n)}\) within \(o(1)\) of the agreement suprema along a subsequence realizing their limsup. Put \(\epsilon_n=m_n^{-1}\exp(\sqrt{\log m_n})\) and let \(D_{i,n}\) consist of points where \(1-p_{i,n}(x)<\epsilon_n\) for the moving cell. Outside \(D_{i,n}\), \(p_{i,n}^{m_n}\le \exp(-m_n\epsilon_n)=o(1)\). Pass to a common weak-* subsequence in \(L^\infty(\gamma_d)\) on which \(1_{A_i^{(n)}}\to f_i\) and \(1_{D_{i,n}}\to g_i\). This follows from boundedness and separability of \(L^1(\gamma_d)\). In particular \(\sum_i f_i=1\), \(0\le f_i,g_i\le1\) and \(\int f_i\,d\gamma_d=p_i\).

Write \(S_i\) for the closed support of the measure \(g_i\gamma_d\). For any \(x\in S_i\), every fixed ball about \(x\) meets \(D_{i,n}\) for all sufficiently large \(n\), by weak-* convergence tested against its indicator. Hence one can choose \(x_n\in D_{i,n}\) with \(x_n\to x\). Fix \(a<r\) and any \(b\in(a,r)\). For all large \(n\), the Gaussian conditional density on \(B(x,a)\) with mean \(s_n x_n\) is bounded below by \((2\pi\sigma_n^2)^{-d/2}e^{-b^2/(2\sigma_n^2)}\). Thus the volume of \(B(x,a)\setminus A_i^{(n)}\) is at most
\[
 \epsilon_n(2\pi\sigma_n^2)^{d/2}\exp(b^2/(2\sigma_n^2))=o(1),
\]
since \(\sigma_n^2\log\epsilon_n\to-r^2/2\). It follows that \(f_i=1\) almost everywhere on \(B(x,r)\) and on \(U_i=\bigcup_{x\in S_i}B(x,r)\), using a countable subcover. The \(U_i\) are disjoint open sets, since \(\sum_i f_i=1\) and every nonempty open intersection has positive mass. Each has mass at most \(p_i\). The nonatomic Gaussian measure permits partitioning their complement to obtain cells \(A_i\supseteq U_i\) of the prescribed masses. Each point of \(S_i\) then has essential distance at least \(r\) from \(A_i^c\). The distance-level argument of A1 shows that
\[
 \limsup_n M_{m_n,\rho_n}(A^{(n)})\le
 \sum_i\int g_i\,d\gamma_d\le\sum_i\gamma_d(S_i)\le E_r(A).
\]
A1 tests every fixed competitor and gives the opposite inequality for the supremum. This also proves attainment. Any fixed \(r>0\) can be realized by a sequence with \(m_n\to\infty\) and \(\sigma_n^2\log m_n=r^2/2\).

Equivalently, maximize \(\sum_i\gamma_d(C_i)\) over closed sets \(C_i\) with pairwise distance at least \(2r\) and \(\gamma_d(C_i+B(0,r))\le p_i\). Empty sets are allowed. The closed cores \(\{d_i\ge r\}\) of a partition satisfy the constraints and have the same masses as the strict cores by A1. Conversely, disjoint open \(r\)-neighbourhoods of feasible cores can be completed to a balanced partition as above.

## A3. A balanced competitor improves the simplex at every positive radius

Let \(k\ge3\), \(d\ge k-1\), and let \(T\) be the balanced regular-simplex partition. Fix \(r>0\). It suffices to work in the active \((k-1)\)-dimensional subspace and take a product with the orthogonal Gaussian factor. In the active subspace write \(n_{ij}=(v_i-v_j)/|v_i-v_j|\) for the inward unit facet normals of cell \(T_i\), where \(v_i\) are the centered simplex vertices. The closed cores are
\[
 C_i=\bigcap_{j\ne i}\{x:n_{ij}\cdot x\ge r\}.
\]
Their open \(r\)-neighbourhoods \(U_i\) are contained in the respective open cone interiors. The Gram matrix of \((n_{ij})_{j\ne i}\) has diagonal \(1\) and off-diagonal \(1/2\). Summing the inequalities and using Cauchy–Schwarz gives
\[
 |x|\ge r\sqrt{2(k-1)/k}>r\quad(x\in C_i).
\]
Every \(U_i\) therefore misses a ball around the origin of positive radius. In particular \(\gamma(U_i)<1/k\) for each \(i\). A sufficiently small common translation \(t\) keeps the neighbourhoods disjoint and their masses below \(1/k\) by continuity. They can still be completed to a balanced partition whose eroded mass is at least \(\gamma(C+t)\) for \(C=\bigcup_i C_i\), by the distance-level argument in A1.

The gradient of \(t\mapsto\gamma(C+t)\) at zero vanishes by simplex symmetry. The gradient is an invariant vector under all permutations of the vertices, and the active subspace has no nonzero invariant vector. Let \(q=k-1\). The Hessian trace in that subspace is
\[
 \int_C (|x|^2-q)\,d\gamma_q(x)>0.
\]
Indeed on each ray the union \(C\) is a tail \([a,\infty)\) in the radial coordinate, or empty. Every finite \(a\) is positive and such rays occur in a set of directions of positive measure. Radial integration gives
\(\int_a^\infty (u^2-q)u^{q-1}e^{-u^2/2}\,du=a^q e^{-a^2/2}>0\).
The Gaussian translation integrals can be differentiated twice by Gaussian domination on a bounded set of translations. A direction of positive second derivative therefore gives a sufficiently small translation for which \(\gamma(C+t)>\gamma(C)=E_r(T)\).

For each fixed \(r\) the resulting balanced competitor can be chosen independently of \(n\). A1 implies that it strictly beats \(T\) in the original agreement problem for every sufficiently large \(n\) along any sequence with \((1-\rho_n)\log m_n\to r^2/2\) and \(m_n\to\infty\). The translation acts on the cores before the balance repair, which makes the strict gain possible while keeping all prescribed masses.

## A4. Small erosion recovers the multi-bubble perimeter problem

With \(k\ge3\) and fixed \(d\ge k-1\), let \(V_d(r)=\max_A E_r(A)\) over balanced partitions, and put \(\mathcal P_\gamma(A)=\tfrac12\sum_i P_\gamma(A_i)\). Then
\[
 \lim_{r\downarrow0}\frac{1-V_d(r)}{2r}=\mathcal P_\gamma(T).
\]
Any sequence of balanced partitions with \(E_r(A)\ge V_d(r)-o(r)\) approaches the simplex orbit in Gaussian measure as \(r\downarrow0\).

For the lower bound on the loss and compactness, use \(w_i(x)=\min(d_i(x)/r,1)\). Almost everywhere \(0\le w_i\le 1_{A_i}\), and \(w_i=1\) on the strict core. Its gradient vanishes almost everywhere outside \(0<d_i<r\) and has norm at most \(1/r\) inside. Consequently
\[
 \sum_i\|1_{A_i}-w_i\|_{L^1(\gamma_d)}\le 1-E_r(A),\qquad
 \frac12\sum_i\int|\nabla w_i|\,d\gamma_d\le\frac{1-E_r(A)}{2r}.
\]
For a sequence with bounded right-hand side, local BV compactness of the \(w_i\) on balls and Gaussian tail control imply subsequential \(L^1(\gamma_d)\) convergence of the indicators to a balanced partition. Weighted variation lower semicontinuity on balls and exhaustion yield the lower bound by the limiting cluster perimeter. These are the same compactness and variation facts used in the two-observation near-one argument, now applied to truncated distances.

For \(T\) itself, the lost mass in each cell is the union of the layers \(0\le n_{ij}\cdot x<r\) inside the cone. The Gaussian mass of each layer divided by \(r\) tends to the Gaussian area of its facet by slicing normal to the facet. At the facet, the other hyperplane boundaries have measure zero in the slice because the normals are pairwise nonparallel. Pair overlaps cost \(O(r^2)\) because the corresponding two Gaussian projections have a bounded joint density. Each facet is counted twice in the cell sum. Thus \((1-E_r(T))/(2r)\to\mathcal P_\gamma(T)\).

[Milman–Neeman, Theorems 1.1 and 1.2](https://arxiv.org/html/1805.10961v3) apply to the limiting finite-perimeter cluster with positive prescribed masses and \(k\le d+1\). Their perimeter minimum and uniqueness show that every subsequential limit of an \(o(r)\)-optimal sequence is a regular-simplex partition, up to rotation, relabeling and null sets. The minimizing simplicial cluster has equal volumes here, which fixes the active translation to zero. This last assertion follows directly from Voronoi scores. If one additive score bias is maximal and another is strictly smaller, exchange the two coordinates in the centered simplex representation. The smaller-bias cell maps into the larger-bias cell, with strict inclusion on an open set where those two scores are highest and the absolute difference of their unbiased scores is smaller than their bias gap. Their masses would be unequal. The subsequence conclusion therefore yields convergence in distance to the simplex orbit.

## A5. Large erosion recovers the two-halfspace leading term

For balanced \(k\ge3\), set \(h=\Phi^{-1}(1-1/k)\) and \(\bar\Phi=1-\Phi\). In every dimension and for every \(r>0\),
\[
 2\bar\Phi(h+r)\le V_d(r)\le
 2\bar\Phi(h+r)+(k-2)e^{-2r^2/3}.
\]
The lower bound comes from the two extreme cells of the balanced quantile slabs. For each individual cell, apply the Exchangeable Gaussians Theorem of Isaksson–Mossel at finite \(m\) to its membership probability, with the halfspace of mass \(1/k\). The respective one-cell limits in A1 bound its strict core mass by \(\bar\Phi(h+r)\).

For three strict cores, their pairwise distances are at least \(2r\). The three-function Prékopa–Leindler argument of [equation (MS7)](MULTI_SAMPLE_SIMPLEX_COUNTEREXAMPLE.md#a-sharp-dimension-independent-upper-bound) applies with \(at=r\). The sum of the three squared pairwise distances gives
\(\tfrac13\sum|x_i|^2-|\bar x|^2\ge 4r^2/3\).
Thus the geometric mean of the three core masses is at most \(e^{-2r^2/3}\). This bounds the third largest core mass, and all subsequent ones. For fixed \(k\), \(V_d(r)/(2\bar\Phi(h+r))\to1\) uniformly over dimensions as \(r\to\infty\).

The positive-radius optimizer is open even for three balanced cells in the plane. A3 rules out the exact simplex at every positive radius, whereas A4 constrains the geometry as the radius vanishes. The two-observation near-one theorem concerns a different objective and its perimeter limit enters here only through A4. All arguments above are analytic. The fixed-dimension optimization in A2 does not provide estimates uniform in dimension.
