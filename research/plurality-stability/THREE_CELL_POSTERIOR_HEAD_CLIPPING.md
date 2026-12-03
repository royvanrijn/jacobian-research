# Joint posterior clipping and score-winner localization

Let \(f_i=1_{A_i}\) be a balanced planar Gaussian partition and
\(t_i=1_{T_i}\) a labeled regular simplex. Write \(e=f-t\),
\(s=\sqrt q\), \(p=T_st\), and \(u=T_se\), where \(0<q<1\).
Thus \(p(x)+u(x)\in\Delta_3\) for every \(x\). All inner products
below use Gaussian measure and sum over the three labels. Denote by
\(Q_q(e)=\|u\|_2^2\) and \(R_{\rm aff}\) the transfer energy and affine
regret of (CSP20).
[Affine regret and joint conditional support](THREE_CELL_SMOOTHED_SCORE_PENALTY.md)

## A joint constraint on the transfer head

For any centered label polynomial \(\lambda\) of degree at most \(N\),
expansion at that polynomial gives
\[
 Q_q(e)\ge 2\langle \lambda,T_se\rangle-\|\lambda\|_2^2
             + D_q(\lambda),\qquad
 D_q(\lambda)=\int\operatorname{dist}\bigl(p(x)+\lambda(x),\Delta_3\bigr)^2
                  \,d\gamma_2(x).
 \tag{PH1}
\]
Indeed \(\|u-\lambda\|^2\) is at least the displayed squared distance
at each observation \(x\), using the single joint label vector
\(p(x)+u(x)\). The linear term depends only on the transfer head
through degree \(N\). The price polynomial may include a constant
term, with zero degree-zero pairing by balance. With the terms
through degree two, (CSP20) and (PH1) give an affine constraint on the
nine independent moment coordinates, keeping the clipping constant.

The supremum of the right side of (PH1) over \(\lambda\) is the
exact minimum posterior energy with that fixed head in the relaxation
\(p+u\in\Delta_3\). To see this, let \(V(h)\) be that minimum at
head \(h=\Pi_{\le N}u\), extended by infinity outside its domain in
the centered label space. The admissible set is convex, bounded and
weakly closed in \(L^2\), hence weakly compact. Weak lower
semicontinuity of the squared norm makes \(V\) closed and convex.
Completing the square gives its conjugate at \(2\lambda\) as
\(\|\lambda\|_2^2-D_q(\lambda)\). The measurable pointwise projection
onto \(\Delta_3\) attains this conjugate. Finite-dimensional
biconjugacy proves the assertion, including boundary heads.

For numerical proposals one can integrate the convex support
\[
 D_q(\lambda)-\|\lambda\|_2^2
 = 2\langle\lambda,p\rangle+S_q(T)
   -\int\max_{z\in\Delta_3}\bigl[2(\lambda+p)\cdot z-|z|^2\bigr]
                          \,d\gamma_2 .
 \tag{PH2}
\]
This removes the cancellation of two large quadratic terms.
The support model (PH1) uses global moments and a single posterior
label vector. It makes no claim to determine the conditional
agreement between two observations from their local states.
[Local Bellman obstruction](GAUSSIAN_BELLMAN_LOCAL_STATE_RIGIDITY.md)

The inequality can also restrict the compact-core body in (B17).
Use \(t^{(1)}=\Pi_1t\) and set
\[
 \psi=2\sqrt{1-q}\,T_s\lambda+\tfrac83 t^{(1)},\qquad
 d_\lambda=\sqrt{1-q}\,(\|\lambda\|_2^2-D_q(\lambda)).
\]
By (CSP20)–(CSP21), \(\langle e,\psi\rangle\le d_\lambda\).
For \(e^c=1_{B_R}e\), every candidate satisfies
\[
 \langle e^c,\psi\rangle\le d_\lambda+
       \int_{B_R^c}[\psi_{T(x)}(x)-\min_j\psi_j(x)]\,d\gamma_2(x).
 \tag{PH3}
\]
This follows by minimizing the omitted transfer at each exterior
point. The left side is a linear functional of the same core
moments in (B17) as soon as its cutoff includes the degree of
\(\lambda\). The added tail term involves only a fixed price.
[Compact-core distant comparison](POSITIVE_CORRELATION_CONTINUATION.md#a-finite-test-for-distant-competitors-on-a-correlation-band)

## Directed broad-band exclusions

On each rectangle of a finite square grid, use its exact Gaussian
mass, conditional means and second moments. Jensen's inequality
for squared distance to \(\Delta_3\) lowers the cell average of
the integrand in (PH1) by its value at the conditional mean of
\(p+\lambda\). For any rational vector \(g\) this value is at least
\[
 2g\cdot\mathbb E_C[p+\lambda]-2\max_i g_i-|g|^2.                 \tag{PH7}
\]
This follows by completing the square against every simplex
vector. The certificate chooses \(g\) by exact rational projection
at a dyadic point near the mean enclosure. It may discard a
nonpositive cell lower bound and the entire complement of the grid.

For each label the conditional reference probability \(p_i(x)\)
is a bivariate Gaussian distribution function with correlation
\(1/2\), with two thresholds given by the reference unit normals
times \(\sqrt{q/(1-q)}\,x\).
At the Gaussian cell centroid, the checker uses Mehler degrees
through 17. The remaining correlation series is bounded by
\(2^{-18}\sqrt{\operatorname{Var}(1_{\{Z\le a\}})
                      \operatorname{Var}(1_{\{Z\le b\}})}\le2^{-20}\).
The second-order correction uses the exact conditional covariance
of the cell and the Hessian of this distribution function at its
centroid. The third spatial directional derivative is bounded by
\(\sqrt6 (q/(1-q))^{3/2}\) in every unit direction, by differentiating
the conditional Gaussian law and using the \(L^2\) norm of the
third Hermite polynomial. Thus the absolute mean remainder is at
most that bound times the largest cell distance to the centroid
times the trace of the conditional covariance, divided by six.
Since the probability vector sums to one, (PH7) charges its error
against the centered dual vector. These enclosures use Arb
arithmetic. The certificate uses the full minimum of the affine
head row on each original-root box.

The retained dyadic prices exclude ten previously unresolved whole
representative boxes at probe \(q=23/25\) and two at probe \(q=97/100\).
All twelve exclusions hold throughout \([79/100,91/100]\), leaving
2454 representatives after combining with the earlier overlays. Each row is independent of the contact rate.
The count concerns the original representative boxes and gives
no unrestricted comparison at any additional rate.
[Directed posterior replay](check_three_cell_posterior_head_clipping.py)
· [Saved dyadic witnesses](three_cell_posterior_head_clipping_verification.json)
· [Prior affine head overlay](THREE_CELL_SMOOTHED_SCORE_PENALTY.md#directed-broad-band-head-exclusions)

## A score-winner chart on an explicit regret neighborhood

Suppose \(r\in[9/10,19/20]\) and the balanced partition \(A\)
is an ordinary winner of the scores \(U^A_i-\beta_i\), with
\(U^A=T_rf\) and real prices \(\beta_i\).
Assume \(0<R_{\rm aff}\le10^{-12}\).
Put \(q=97/100\), \(b=r^2/q\) and
\[
 h=3600\sqrt{R_{\rm aff}} .
\]
Then there is exactly one triple tie in \(B_2\), lying in \(B_{3h}\).
At every active tie of labels \(i,j\) in \(B_2\), the actual gradient
of \(U^A_i-U^A_j\) points within \(1/5\) radians of the inward
reference normal \(n_{ij}\), and the difference has normal
derivative greater than \(2/3\).
Writing \(x=\sigma v_{ij}+t n_{ij}\) in the reference pair frame with
\(v_{ij}\) the outward ray tangent, the active ties satisfy
\(|t|\le h,\ \sigma\ge-2h\). For \(4h\le\sigma\le1\) the
interface in the strip \(|t|\le2h\) is a single smooth graph.
If \(R_{\rm aff}=0\), the partition equals \(T\) almost everywhere.

Here is the quantitative estimate. First, the unconditional
near-tie comparison (CSP16) at zero smoothing correlation, by its
continuous limit, gives ordinary label mismatch
\(d\le(11/5)\sqrt{R_{\rm aff}}\).
Also \(\sqrt{Q_q(e)}\le(31/10)\sqrt{R_{\rm aff}}\) by (CSP20).
For the conditional differences
\(\Delta U_{ij}=(U^A_i-U^A_j)-(U^T_i-U^T_j)\), the Mehler
reproducing identity gives
\[
 \begin{split}
 |\Delta U_{ij}(x)|^2&\le 2 M_b(x,x) Q_q(e),\\
 |\partial_\xi\Delta U_{ij}(x)|^2
   &\le 2 M_b(x,x) Q_q(e)
       \left[\frac b{1-b^2}
                   +\frac{b^2}{(1+b)^2}(\xi\cdot x)^2\right]
       \quad(|\xi|=1),\\
 M_b(x,x)&=\frac{\exp\!\left(\frac b{1+b}|x|^2\right)}{1-b^2}.
 \end{split}                                                    \tag{PH4}
\]
Apply Cauchy–Schwarz to \(T_{r/\sqrt q}(u_i-u_j)\) and its
derivative. The kernel norms are \(M_b(x,x)\) and the mixed
directional derivative of \(M_b(x,y)\) at \(y=x\), by the OU
semigroup identity. Here \(b<15/16\).

For each pair \(i,j\) use the rectangles with
\(1\le\sigma\le2\) and \(0<\pm t<200d\).
They lie in their respective reference sectors and their Gaussian
mass exceeds \(d\) since the density is greater than \(1/100\)
throughout \(1\le\sigma\le2,\ |t|\le1/4\). Each rectangle
therefore has an actual winner of its own reference label.
The reference score gap in the rectangle is bounded above by
\(2\phi(0)r|t|/\sqrt{1-r^2}\le3|t|\) by reflection.
Using the winner inequalities at the two points and (PH4), we obtain
\[
             |\beta_i-\beta_j|\le600d+12\sqrt{Q_q(e)}.
 \tag{PH5}
\]
The bound on the kernel here uses \(|x|^2\le65/16\) and
\(\exp(65/32)<8\). The price difference and the score error on
\(B_2\) sum to at most \(600d+27\sqrt{Q_q(e)}\), since the
first line of (PH4) gives error at most \(5\exp(1)\sqrt{Q_q(e)}\)
there.

For \(x\in T_j\) with \(t=n_{ji}\cdot x\ge0\), the reference
gap satisfies \(U^T_j-U^T_i\ge(2/5)\min(t,1/4)\). In pair
coordinates the conditional law has mean \((r\sigma,rt)\) and
standard deviation \(\omega=\sqrt{1-r^2}\). The reference sector is
\(\{t\ge0,\ \sigma\ge-t/\sqrt3\}\). In the reflected
normal integral keep the part with normal variable \(z\ge rt\).
Its tangential threshold has conditional probability at least
\(1/2\) because \(\sigma\ge-t/\sqrt3\). This gives
\(\tfrac12[\Phi(2rt/\omega)-1/2]\), which is at least the claimed
bound by \(2r/\omega>4\) and \(\phi(1)>1/5\).
An actual winner \(i\) at \(x\in B_2\) therefore obeys
\[
 (c_j-c_i)\cdot x\le h \qquad\text{for every }j,                 \tag{PH6}
\]
where the \(c_i\) are the unit bisectors divided by \(\sqrt3\).
Indeed the adjusted pair score error is at most
\(600d+27\sqrt{Q_q(e)}<(2/5)h\) and \(h<1/4\).
Take \(j\) first to be the reference winner, then use its
reference linear-score order against the other label.
Applying (PH6) to both active labels gives \(|t|\le h\) and
\(\sigma\ge-2h\). Applying it to all three at a triple gives
\(|x|\le\sqrt6 h<3h\), using \(\sum_i(c_i\cdot x)^2=|x|^2/2\).

At the supporting line \(t=0,\sigma\ge0\), the reference gradient
is purely normal by reflection. Its inward component is at
least \((r/\omega)\phi(0)>4/5\): differentiate the reflected
normal integral at zero and use the tangential probability
at least \(1/2\) for every \(z\ge0\). Throughout the plane the
Hessian of the reference difference has operator norm at most
\(\sqrt2\,r^2/(1-r^2)<14\), by two derivatives of the Gaussian
conditional law and Cauchy–Schwarz in the normal score variable.
Move from \((\max(\sigma,0),0)\) to the tie, a distance at most
\(\sqrt5 h\). This changes its reference gradient by at most
\(32h\). The derivative error in (PH4) is at most
\(45\sqrt{Q_q(e)}\) on \(B_2\). Thus the total vector error
at a tie is below \(3/25\), which gives the asserted component
and angle bounds. The two gradients against label three are
linearly independent at all triple ties and their determinants
have the same sign.

For degree on the unit circle use the centered adjusted scores
and \(x\mapsto(c_i\cdot x)_i\). For an actual winner \(i\)
and a smallest reference linear-score label \(k\), (PH6) gives
\(c_i\cdot x>c_k\cdot x\), since the range of the reference
linear scores is at least \(1/\sqrt6\). The smallest label
cannot be any actual winner, so the actual score of \(i\)
is strictly higher than that of \(k\). The straight homotopy
misses zero, giving degree of magnitude one. All triple ties
are isolated with the same determinant sign, and they lie
within this circle. There is exactly one. Finally, within
\(4h\le\sigma\le1, |t|\le2h\) the spectator cannot win by
(PH6), as one of the first two linear scores exceeds the
spectator by at least \(\sqrt3\,\sigma/2>h\).
At the two strip ends the reference pair gap exceeds \(h\) in
linear-score units, so the two actual labels are strict
winners at opposite ends. There is exactly one crossing,
since any zero is an active tie with positive inward
derivative. The implicit function theorem supplies the graph.
The regret-zero case follows since all reference score
ties of the linear scores have Gaussian measure zero.

This chart uses exact Gaussian smoothing and applies to
stationary winners without a near-one scaling hypothesis.
It controls the central geometric fit. The full measurable
energy comparison on this neighborhood would require normal
graph and exterior estimates compatible with the local
interface gap. The compact-core test (B17) with the added
rows (PH3) still requires a strict margin on its entire
distant domain.
