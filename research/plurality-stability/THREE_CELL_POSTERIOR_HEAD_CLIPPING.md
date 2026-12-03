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

## A right-contact obstruction in the spectral relaxation

The absolute and transfer spectra, (CSP20) at every orientation,
Parseval and every stated anchor can coexist with a rightmost contact
and a whole interval of apparent failure in the spectral relaxation.
The following example makes explicit where pointwise assignment enters.

Let \(t=1_T\) be the regular three-sector simplex in the plane,
\(t_m=\Pi_m t\), and \(w_m=\|t_m\|_2^2\). Known coefficients from its
exact noise-stability formula are
\[
 w_1=\frac9{8\pi},\quad
 w_2=\frac9{16\pi^2},\quad
 w_3=\frac9{64\pi},\quad
 w_4=\frac{15}{64\pi^2},\quad
 w_5=\frac{297}{5120\pi}.
\]
In particular each is strictly positive.
Let \(77/100<a<b\), with \(b\in[79/100,91/100]\), and set
\[
 d_\epsilon(s)=\epsilon s(1-s)(s-a)(s-b).
\]
Prescribe \(v_m=w_m-[s^m]d_\epsilon(s)\) for positive degrees.
For sufficiently small positive \(\epsilon\), all these weights are
nonnegative, with degrees one through four strictly positive.
Because \(d_\epsilon(1)=0\), their sum is \(2/3\).
A profile with weights \(v_m\) satisfies the simplex upper comparison
at every lower anchor \(s<a\) and every upper anchor \(s>b\).
It has a strict surplus on \((a,b)\) and ties at \(b\), with
\[
 d_\epsilon'(b)=\epsilon b(1-b)(b-a)>0.
\]
Thus it satisfies the rightmost-contact derivative inequality, with
strictness, while representing a strict interval of abstract failure.

Define a balanced \(L^2(\gamma_2)^3\) vector \(f\) as follows.
Take \(\Pi_0 f=(1,1,1)/3\) and
\[
  f_m=\sqrt{v_m/w_m}\,t_m\quad(1\le m\le4),\qquad
  f_m=t_m\quad(m\ge6).
\]
For \(m=5\), use an orthogonal copy \(u_5\) of the three target
coefficient vectors. In detail the degree-five planar Hermite
space has dimension six. The three vectors \(t_{5,i}\) have
equal norm \(\sqrt{w_5/3}\), sum to zero, and have mutual inner
products \(-w_5/6\). Their span therefore has dimension two.
Take two orthonormal degree-five functions of angular order three
and on them place three vectors \(u_{5,i}\) of norm \(\sqrt{w_5/3}\)
at mutual angles \(120^\circ\). This angular subspace can be obtained
by projecting the real and imaginary parts of
\(|y|^2(y_1+iy_2)^3\) onto degree five. The projections preserve angular
order and their top-degree terms, so they are nonzero and span that
two-dimensional space. Every 120-degree sector has zero Fourier
coefficient of angular order three. Hence the chosen vectors are
perpendicular to every rotated simplex degree-five coefficient,
including \(t_{5,j}\). They have the same Gram matrix and zero sum.
Put
\[
  f_5=\cos\theta\,t_5+\sin\theta\,u_5 .
\]
Then \(\|f_5\|^2=w_5=v_5\), each label has its required individual
degree-five norm, and \(W_5(e)=2w_5(1-\cos\theta)\) for \(e=f-t\).
The transfer mass in the first four degrees is
\[
  U_\epsilon=\sum_{m=1}^4 w_m(\sqrt{v_m/w_m}-1)^2=O(\epsilon^2).
\]
For sufficiently small \(\epsilon\), choose the angle by
\(2w_5(1-\cos\theta)=2\epsilon-U_\epsilon\), which is in
\((0,2w_5)\). Thus the total transfer mass is exactly \(2\epsilon\).

Each \(f_i\) has mean \(1/3\) and squared norm \(1/3\), since its
positive-degree squared norms are \(v_m/3\) and these sum to \(2/9\).
The label sum is one since the positive-degree vectors sum to zero.
The absolute and transfer spectral identities, including each
same-degree polarization and Cauchy–Schwarz condition, hold for
these actual \(L^2\) vectors. The first-moment matrix is a positive
scalar multiple of the reference's first-moment matrix, so it
satisfies the aligned positive-semidefinite gauge. Moreover the
algebraic overlap matrix with the simplex has the exact entries
\[
  \langle f_i,t_i\rangle=\frac13-\frac{\epsilon}{3},\qquad
  \langle f_i,t_j\rangle=\frac{\epsilon}{6}\quad(i\ne j).
\]
Indeed each positive-degree mixed Gram matrix is a nonnegative
scalar multiple of that of \(t_m\). Its aggregate trace, including
the constant degree, is \(1-\epsilon\) by the exact norm identity.
Equal diagonal and off-diagonal entries and the label sum give
the two claimed values. Thus all overlap entries are nonnegative,
and the exact algebraic mismatch is
\(1-\langle f,t\rangle=\epsilon=\frac12\|f-t\|_2^2\).

The affine regret is interpreted by its linear algebraic formula
\[
 R_{\rm aff}=\frac{2\sqrt{2\pi}}3
                    [w_1-\langle f_1,t_1\rangle].
\]
Since \(v_1=w_1-\epsilon ab\), the elementary square-root inequality
gives
\[
 4\phi(0)R_{\rm aff}
 =\tfrac83(w_1-\sqrt{v_1w_1})
 \ge \tfrac43 ab\,\epsilon >\tfrac45\epsilon .
\]
For every trial \(q\in(0,1)\),
\[
 \sqrt{1-q}\sum_m q^m W_m(e)
 \le U_\epsilon+2\epsilon\max_{q\in(0,1)}\sqrt{1-q}\,q^5
 \le U_\epsilon+\frac{2\epsilon}{\sqrt{11}}
 <\tfrac45\epsilon
\]
when \(\epsilon\) is small. The maximum is at \(q=10/11\).
This proves all the aligned CSP20 inequalities, together with the
absolute stability constraints and the exact nonnegative algebraic
overlap bookkeeping above.

Pointwise assignment feasibility fails. If \(f\) were
a simplex-valued fractional assignment, its individual mean and
squared norm would force each component to be an indicator almost
surely. But \(f_i-t_i\) is a polynomial of degree at most five,
nonzero for at least one label by its first moment. A continuous
nonconstant polynomial cannot take values in \(\{-1,0,1\}\) almost
surely under a full-support Gaussian measure. This establishes failure of pointwise assignment feasibility.
[Exact simplex stability](check_three_cell_signed_contact_coupled.py)

### Rotated spectral probes

The same construction satisfies (CSP20) against every rotated reference
\(t^\theta\), after choosing \(\epsilon\) small enough uniformly in
\(\theta\) and in the trial rate \(q\). In fact
\(f_m=c_m t_m\) for \(m\le4\), with \(c_m-1=O(\epsilon)\).
In degree five the target component is \(c_5t_5\), where
\(c_5=\cos\theta_{\rm aux}\) and \(c_5-1=O(\epsilon)\); the orthogonal
component has zero inner product against any rotated target by the
angular choice above. If \(e=f-t\), the cross term upon expanding
\(Q_q(f-t^\theta)\) around \(t-t^\theta\) is therefore
\[
 2\sum_{m=1}^5 q^m(c_m-1)
                         [w_m-\langle t_m,t_m^\theta\rangle].
\]
The representation of physical rotations on chaos \(m\) has angular
orders at most \(m\). Thus the bracket is at most \(m^2w_m\theta^2/2\)
for \(\theta\) measured near the identity. The cross term is
\(O(\epsilon\theta^2)\), uniformly in \(q\). Also
\[
 4\phi(0)\bigl(R_\theta(f)-R_\theta(t)\bigr)
   =\tfrac83 w_1(1-c_1)\cos\theta
   \ge \tfrac43 ab\,\epsilon\cos\theta
\]
whenever \(\cos\theta\ge0\), since the degree-one vectors transform
linearly under rotation. The aligned transfer contribution is at
most \((1/20+2/\sqrt{11})\epsilon\) for small \(\epsilon\).
Since \((4/3)ab>4/5\), fix a sufficiently small angular neighborhood
of zero so that the added regret dominates this transfer contribution
and the cross term. In that neighborhood apply the true comparison
between \(t\) and \(t^\theta\) to the unchanged term.

Away from that neighborhood the true inequality
\[
 \sqrt{1-q}\,Q_q(t-t^\theta)\le4\phi(0)R_\theta(t)
\]
has strict and uniform slack. To see pointwise strictness in its
mass-price proof, fix any finite posterior center and any unit
centered price direction \(v\). Equality in the bound on the
second derivative would require first that
\(\max v_i-\min v_i=\sqrt2\), so \(v\) has the two opposite
nonzero entries of a binary contrast and a strictly intermediate
third entry. The directional derivative of the maximum takes
that intermediate value on a set of positive posterior probability,
since each of the three affine winner regions has interior at
finite prices. It therefore fails the equality condition in the
Gaussian bound using the extreme derivative values on the two
sign half-lines. This proves a strictly smaller Hessian at each
finite price. Testing the nonzero price proportional to the
posterior mass difference gives a strict bound wherever those
masses differ. For \(0<q<1\) and nonzero reference rotation, they
differ on a set of positive Gaussian probability by injectivity
of \(T_{\sqrt q}\). At \(q=0,1\) the displayed left side is zero
by balance and bounded \(L^2\) norm, respectively. The right
side is positive away from the identity. Continuity on the
compact product of trial rates and angles away from the identity
gives the claimed uniform slack. The perturbed expressions
converge uniformly there to the true ones, so they preserve
the inequality for sufficiently small \(\epsilon\).

Hence positive Hermite weights, their exact shared transfer spectra,
the complete aligned and rotated affine-regret spectral family,
nonnegative overlap bookkeeping, and all lower and conditional upper
anchors still permit this abstract interior contact. Realizability
of label functions is the missing restriction.
