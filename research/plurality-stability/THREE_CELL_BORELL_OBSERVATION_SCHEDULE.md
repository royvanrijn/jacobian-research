# Critical late-time scale for varying the Borell observation correlation

Fix an endpoint correlation \(0<\rho<1\). For heat time \(s>0\)
put \(t=e^{-2s}\), \(P_s=T_{\sqrt t}\) and write
\(u_i=P_s1_{A_i}\), \(v_i=\Phi^{-1}(u_i)\), \(a_i=\nabla v_i\).
For a balanced ordinary three-label partition \(A\), define
\[
 \mathcal B_A(s,\lambda)
   =\mathbb E_\lambda\sum_i J_r(u_i(X),u_i(Y)),
 \qquad
 r=\frac{\rho-\lambda t}{1-t},
 \quad \rho\le\lambda\le\min(1,\rho/t).
\]
Here \(J_r\) is the binary Gaussian agreement kernel on lower
tails and \(k_r\) is the bivariate Gaussian density. This is
the two-correlation interpolation in (BR1). The actual
partitions and labels are shared by all terms.
[Fixed-observation interpolation (BR1)](THREE_CELL_BORELL_REVEAL_INTERPOLATION.md)

There is a sharp late-time scale for this family in the
following fixed-input sense. Allow \(\lambda=\lambda(s)\)
to vary in its admissible range.

- If \((\lambda(s)-\rho)/t\to\infty\), then for every fixed
  balanced ordinary \(A\) other than a regular simplex,
  \(\mathcal B_T(s,\lambda(s))>\mathcal B_A(s,\lambda(s))\)
  for all sufficiently large \(s\). The entrance time may
  depend on \(A\).
- If \((\lambda(s)-\rho)/t\) is bounded on any sequence
  tending to infinite \(s\), then an ordinary balanced
  planar \(A\) has the strict reverse comparison along a
  subsequence, despite \(S_\rho(A)<S_\rho(T)\). The input
  can be chosen to be an arbitrarily small compact radial
  twist of \(T\). If the ratio is eventually bounded then
  the reversal holds at every sufficiently large \(s\).

Thus no bounded multiple of the scale \(e^{-2s}\) moves
the observation far enough off the diagonal to make the
late comparison eventual for every fixed input. A
larger displacement restores the late comparison only.
It gives no sign control on the complete interpolation.

## Observation derivative

For fixed \(s\), Gaussian differentiation in \(\lambda\)
and the bivariate heat equation in the residual
correlation give the exact identity
\[
 \partial_\lambda\mathcal B_A(s,\lambda)
 =\mathbb E_\lambda\sum_i
    k_r(v_i(X),v_i(Y))
           \left[a_i(X)\cdot a_i(Y)-\frac{t}{1-t}\right].
                                                               \tag{OS1}
\]
Indeed \(\partial_\lambda\mathbb E_\lambda g(X,Y)
=\mathbb E_\lambda\sum_j\partial_{x_j}\partial_{y_j} g(X,Y)\)
for a fixed smooth test; this follows by differentiating
the Gaussian density and integrating its mixed derivative
by parts. For \(g=J_r(u_i(X),u_i(Y))\) the mixed spatial sum
is \(k_r(v_i(X),v_i(Y))a_i(X)\cdot a_i(Y)\), while
\(\partial_r J_r=k_r\) and
\(\partial_\lambda r=-t/(1-t)\).
The quantile gradient bound \(|a_i|\le\sqrt{t/(1-t)}\)
justifies the calculation by the same clipping and cutoff
as in (BR1). On compact interior time intervals the
right side is uniformly dominated. Coupling
\(Y=\lambda X+\sqrt{1-\lambda^2}Z\) and passing to the
limit extends the integrated identity to the endpoint
\(\lambda=1\). Formula (OS1) is nonpositive.

For a differentiable path, combining (OS1) with (BR1) gives
\[
 \frac{d}{ds}\mathcal B_A(s,\lambda(s))
   =\mathbb E_\lambda\sum_i k_r(v_i,v_i')
        \left[(\lambda-\lambda'/2)|a_i-a_i'|^2
             +(\lambda-r-\lambda'/2)
                  \left(\frac{2t}{1-t}-|a_i|^2-|a_i'|^2\right)
        \right].                                           \tag{OS2}
\]
In particular a sufficient condition for monotonicity is
\(\lambda'\le2(\lambda-r)\), since \(r\ge0\). The upper
admissible branch \(\lambda=\rho/t\) for \(t\ge\rho\)
leaves the value exactly \(S_\rho(A)\) through \(r=0\),
independently of \(A\). This explains why monotonicity
under variation of the observation parameter is not itself
an ordering between inputs.

### A path that separates the two joint charges

Fix a residual correlation \(r_0\in(0,\rho)\). Start on
\(\lambda=r_0+(\rho-r_0)/t\) until
\(t_0=(\rho-r_0)/(1-r_0)\), then keep \(\lambda=1\).
On the first part \(r=r_0\) and \(\lambda'=2(\lambda-r_0)\).
Thus (OS2) reduces exactly to
\[
 \frac{d}{ds}\mathcal B_A
    =r_0\mathbb E_\lambda\sum_i k_{r_0}(v_i,v_i')
                          |a_i-a_i'|^2 .
\]
On the second part the paired values coincide and only the
weighted conditional centroid deficit from (BR2) remains.
As \(s\downarrow0\) the first part starts at \(S_\rho(A)\).
For instance, couple the observations by the Gaussian
representation for \(\lambda(s)\to\rho\). The smoothed
indicators converge in \(L^1\) at either marginal, and
the coupled second indicators converge in probability by
Gaussian \(L^1\) approximation with bounded continuous
functions. The kernel \(J_{r_0}\) on indicator values is just
their product. The common late endpoint is
\(3J_\rho(1/3,1/3)\).

This splits the total deficit at any desired reveal scale
into an early two-point gradient-difference integral and a
late single-observation conditional centroid integral.
Both parts retain one underlying partition and balance.

## Late value and derivative

Write
\[
 q=\Phi^{-1}(1/3),\quad I=\phi(q),\quad k_0=k_\rho(q,q),
 \quad b_i=\int x1_{A_i}\,d\gamma,\quad C_i=\int
         (xx^{\mathsf T}-\mathrm{Id})1_{A_i}\,d\gamma .
\]
Let \(W_A=\sum_i|b_i|^2\), \(B_i=C_i+(q/I)b_i b_i^{\mathsf T}\),
and \(H_A=\sum_i\|B_i\|_{\mathrm F}^2\).
Mehler differentiation at \(t=0\) yields
\[
 u_i(x)\to1/3,\qquad
              a_i(x)/\sqrt t\to b_i/I ,
\]
uniformly on compact sets of \(x\). The latter follows from
\(\nabla P_s1_{A_i}(x)/\sqrt t\to b_i\), obtained by
differentiating and shifting the Gaussian conditional density.
Since \(|a_i|/\sqrt t\le1/\sqrt{1-t}\) and \(k_r\) stays
bounded at small \(t\), dominated convergence in (OS1)
gives, for each fixed \(A\),
\[
 t^{-1}\partial_\lambda\mathcal B_A(s,\lambda)
        =k_0(W_A/I^2-3)+o(1)                               \tag{OS3}
\]
uniformly in \(\lambda\in[\rho,1]\) as \(s\to\infty\).
For uniformity, couple \(Y\) to independent \(X,Z\) as
above. For each fixed \(X,Z\), all allowed \(Y\) lie in a
compact set and \(r\to\rho\) uniformly. Then use domination
for the supremum of the pointwise error.

At \(\lambda=\rho\), \(\mathcal B_A=F_s(A)\) and integration
of (BS3) gives
\[
 F_s(A)=3J_\rho(1/3,1/3)
              -\frac{\rho(1-\rho)k_0}{2I^2}\,t^2 H_A
              +o(t^2).
\]
Consequently, writing \(\delta=\lambda-\rho\),
\[
 \mathcal B_T(s,\lambda)-\mathcal B_A(s,\lambda)
  =\frac{k_0}{I^2}
       \left[\delta t(W_T-W_A)
              -\frac{\rho(1-\rho)}2 t^2(H_T-H_A)\right]
       +o(t^2)+o(\delta t),                                \tag{OS4}
\]
with both error terms uniform in the allowed observation
correlations for fixed \(A\). The first-moment simplex
inequality is strict for any other ordinary balanced
partition, so \(W_T-W_A>0\). This proves the claimed late
ordering when \(\delta/t\to\infty\).
[Strict first-moment and late tensor comparisons (BS3), (BS7)](THREE_CELL_JOINT_BORELL_STACKING.md)

For a fixed \(\theta\ge0\), the path
\(\lambda(s)=\rho+\theta t\) eventually satisfies the
admissibility conditions. On this path the actual
dissipation also has the expansion
\[
 t^{-2}\frac{d}{ds}\mathcal B_A(s,\rho+\theta t)
       \longrightarrow
       \frac{2\rho(1-\rho)k_0}{I^2}H_A
           +4\theta k_0(3-W_A/I^2).                         \tag{OS5}
\]
To see this in (OS2), use \(\lambda'=-2\theta t\).
The first normalized gradient difference square has
the same limit as in (BS3), with observation correlations
now tending to \(\rho\). The proof of (BS3), using
\(a_i=\sqrt t\,b_i/I+t B_i x/I+O(t^{3/2}(1+|x|)^C)\)
on growing Gaussian cutoffs, is uniform for observation
correlations in a compact neighborhood of \(\rho\)
because the marginals are fixed. The second coefficient
is \(2\theta t+O(t^2)\); its normalized gradient shortfall
tends to \(2(3-W_A/I^2)\) after summing and including
the density \(k_0\). This proves (OS5) without
differentiating an asymptotic remainder.

## Radial twists force an unbounded mixing threshold

Let \(\mu_j\) be the Gamma radius law of shape \(1+j/2\),
for \(j=1,2\), in the radial coordinate \(v=|x|^2/2\).
Choose a fixed nonzero smooth bump \(H_0\) supported in
\((0,1)\). Rotate every circular simplex slice by
\(\epsilon H_R(v)\), where \(H_R(v)=H_0(v-R)\).
Write \(A_{\epsilon,R}\) for the resulting ordinary
balanced planar partition. The original slice widths
and three-label compatibility are preserved exactly.

Use the angular coefficients in (BS4):
\[
 B=\frac{\sqrt3}{2\sqrt{2\pi}},\quad
 c=\frac{\sqrt3}{4\pi},\quad a=-\frac{qB^2}{I},\quad c<a<2c.
\]
For a sector centered at angle zero, radial Gaussian
integration gives centroid \(B(1,0)\), and a traceless
second moment with diagonal entries \(c,-c\). In fact
\(\mathbb E|X|=\sqrt{\pi/2}\) and \(\mathbb E|X|^2=2\);
the two normalized angular integrals are
\(\sin(\pi/3)/\pi\) and \(\sin(2\pi/3)/(2\pi)\).
The sign \(c<a<2c\) can be checked with rational bounds.
Writing \(x_0=43/100,\ x_1=431/1000\), bound
\((2\pi)^{-1/2}\) between \(39894/10^5\) and
\(39895/10^5\) using \(3.14159<\pi<3.14160\).
Integrate the degree-four upper and degree-six lower
alternating Taylor polynomials of \(e^{-x^2/2}\) to
certify \(\int_0^{x_0}\phi<1/6<\int_0^{x_1}\phi\).
The corresponding pointwise polynomials give
\(363/1000<I<365/1000\). These inequalities imply
\(1<(\sqrt3/2)(-q/I)<2\), which is \(1<a/c<2\).

The two first polar coefficients of the twist are
\(P_1=\mathbb E_{\mu_1}e^{\mathrm i\epsilon H_R}\) and
\(P_2=\mathbb E_{\mu_2}e^{2\mathrm i\epsilon H_R}\).
Each \(H_A\) cell summand is
\(2c^2|P_2|^2-2ca\operatorname{Re}(P_2\overline{P_1}^{\,2})
+a^2|P_1|^4\).
Put \(m_j=\mathbb E_{\mu_j}H_R\) and
\(V_j=\operatorname{Var}_{\mu_j}(H_R)\). Expanding to
second order at fixed \(R\) gives the coefficients
\[
 \begin{split}
 W_T-W_{A_{\epsilon,R}}
   &=3B^2 V_1\epsilon^2+o(\epsilon^2),\\
 H_{A_{\epsilon,R}}-H_T
   &=3\big[4c(a-2c)V_2+2a(c-a)V_1
                 +4ca(m_2-m_1)^2\big]\epsilon^2
                                  +o(\epsilon^2).         \tag{OS6}
 \end{split}
\]
For the last identity
\(\operatorname{Re}(P_2\overline{P_1}^{\,2})
 =1-\epsilon^2[2V_2+V_1+2(m_2-m_1)^2]+o(\epsilon^2)\);
this accounts for the two tilted means even though the bump
does not have zero mean under either tilt.

The Radon–Nikodym derivative of \(\mu_2\) with respect
to \(\mu_1\) on the support of the bump lies between
\(\Gamma(3/2)\sqrt R\) and \(\Gamma(3/2)\sqrt{R+1}\).
Also
\(m_j^2\le\mu_j([R,R+1])\,\mathbb E_{\mu_j}H_R^2\).
Therefore
\[
 \frac{V_2}{V_1}\sim\Gamma(3/2)\sqrt R,\qquad
               (m_2-m_1)^2=o(V_2)
                        \quad(R\to\infty).
\]
It follows from (OS6) that
\[
 \lim_{R\to\infty}\frac1{\sqrt R}\lim_{\epsilon\to0}
       \frac{H_T-H_{A_{\epsilon,R}}}
            {W_T-W_{A_{\epsilon,R}}}
      =\frac{4c(2c-a)}{B^2}\Gamma(3/2)>0.                   \tag{OS7}
\]
For a given bound \(\theta\le C\) on \(\delta/t\), choose
\(R\) large and then one fixed nonzero sufficiently small
\(\epsilon\) so the displayed unscaled ratio exceeds
\(2C/[\rho(1-\rho)]\) strictly. Formula (OS4) then gives
\(\mathcal B_T<\mathcal B_A\) along every sufficiently
late time satisfying \(\delta/t\le C\).
For the differentiable critical path
\(\delta=\theta t\), formula (OS5) also gives
\(\frac d{ds}\mathcal B_T>\frac d{ds}\mathcal B_A\)
at all sufficiently late times. Both strict reversals
use the same input.

Finally \(S_\rho(A_{\epsilon,R})<S_\rho(T)\) for small
nonzero \(\epsilon\). For fixed two radii with equal-width
arcs, the angular Gaussian interaction is strictly
maximized when the two arc centers coincide. One can
differentiate the convolution over the two moving arcs,
using that \(e^{\kappa\cos\theta}\) decreases strictly
with circular distance and \(\kappa>0\). The compact twist
has a positive-measure collection of pairs of radii with
centers that differ modulo \(2\pi\). This is the strict
equal-width comparison used in (BS4). No moving source
partition is needed when \(s\) tends to infinity.


## Uniform late ordering among actual maximizers

Fix a compact correlation band \(J\subset(0,1)\). There are
\(\theta<\infty\) and a common time \(s_0\) such that at every
\(\rho\in J\) and \(s\ge s_0\), the observation path
\(\lambda=\rho+\theta e^{-2s}\) satisfies
\[
  \mathcal B_T(s,\lambda)>\mathcal B_A(s,\lambda),\qquad
  \frac{d}{ds}\mathcal B_T(s,\lambda(s))<
               \frac{d}{ds}\mathcal B_A(s,\lambda(s))
\]
for every actual nonsimplex maximizer at \(\rho\), if any exist.

By dimension reduction take the candidate in two dimensions.
The first-moment loss on these maximizers has a strictly positive
lower bound \(\eta_J\). Otherwise a sequence with first-moment loss
tending to zero has a strongly convergent subsequence, by compactness
of actual maximizers on the band. Its limit achieves the simplex
first-moment maximum, hence is the simplex up to its symmetries.
The uniform local simplex comparison on \(J\) then rules out the
original sequence of nonsimplex maximizers.
[Strong compactness and uniform local comparison](POSITIVE_CORRELATION_CONTINUATION.md)

The moments \(W_A,H_A\) are bounded uniformly on the fixed planar
space. The errors in (OS4) and (OS5) are uniform in the partition
on \(J\). In the density differentiation used for (BS3), the
remainder bounds on the expanding cutoffs use only
\(|1_{A_i}|\le1\) and the bounded moments of a Gaussian. The
complements of the cutoffs are dominated using the normalized
gradient cap, the uniformly bounded bivariate densities and the
two static Gaussian marginals. The compact-domain convergence
and the domination in (OS3) use the same uniform bounds. All
residual correlations at large times stay in a compact subinterval
of \((0,1)\).

Take \(M\) to bound \(|H_T-H_A|\) over all balanced planar inputs
and choose \(\theta>M/(8\eta_J)\). The coefficient in (OS4) after
division by \(t^2\) is then strictly positive with a uniform
margin, using \(\rho(1-\rho)/2\le1/8\). The derivative coefficient
in (OS5) has the opposite sign with the same margin times four.
The path is admissible at all sufficiently late times since
\(\sup J<1\). This validates a late portion of the comparison
for the actual class of interest. The intermediate times still
require an inequality that uses maximizing structure.

## Exact obstruction to uniform late ordering on scaled rays

The positive result in (OS4) concerns each fixed input.
Uniform ordering over all balanced partitions is stronger.
There is an observation threshold \(\Lambda_*(\rho)\)
strictly between \(\rho\) and \(1\) for the scaled-ray
mechanism below. If a sequence of observation correlations
at times \(s\to\infty\) has any limit
\(\lambda_0<\Lambda_*(\rho)\), then at every sufficiently
late time on that sequence there is an ordinary balanced
compact radial twist, arbitrarily close to \(T\), for
which \(\mathcal B_A(s,\lambda)>\mathcal B_T(s,\lambda)\).
In particular this applies to every schedule
\(\lambda(s)\to\rho\), even one with
\((\lambda(s)-\rho)/t\to\infty\). For such a schedule,
each fixed nonsimplex input eventually has the correct
ordering, but the entrance time is not uniform.

Write \(G_1\) for Euclidean convolution by a standard
Gaussian density and set \(V_i=\Phi^{-1}(G_1*1_{T_i})\).
The simplex cones give the exact identity
\(v_i(x)=V_i(hx/\sqrt{1-t})\), \(h=\sqrt t\). On a
fixed simplex pair ray let \(\tau\) be its outward
tangent and choose \(n=J\tau\) toward the cell \(i\) on
the counterclockwise side; the other cell is \(j\).
Use the scalar function
\[
 m(z)=\partial_n V_i(z\tau),\qquad z\ge0.
\]
At a fixed \(z>0\), consider a source point on that ray
at physical radius \(z/\alpha\), where
\(\alpha=t/\sqrt{1-t}\). At the simplex, the synthesized
score is
\[
 \Psi_i=P_s\left(2\mathbb E_\lambda[
         J_{r,1}(u_i(X),u_i(Y))\mid X=\cdot]\right).
\]
Its exact normal derivative at this source point is
\[
 \partial_n \Psi_i(z\tau/\alpha)=
 \frac{2\alpha}{\sigma_r}\,
 \mathbb E\left[\phi\left(\frac{V_i(B)-r V_i(A)}{\sigma_r}\right)
              \left(\lambda\partial_nV_i(B)-r\partial_nV_i(A)\right)\right],
 \quad
 \begin{cases}
   A=z\tau+\sqrt t Z,\\
   B=\lambda A+\sqrt{t/(1-t)}\sqrt{1-\lambda^2}Z',
 \end{cases}                                                \tag{OS8}
\]
where \(\sigma_r=\sqrt{1-r^2}\) and \(Z,Z'\) are
independent standard planar Gaussians. In fact the outer
\(P_s\) makes \(hX/\sqrt{1-t}=\alpha x+\sqrt t Z\);
conditioning the inner \(Y\) gives the displayed \(B\).
Then use
\(J_{r,1}(p,q)=\Phi((\Phi^{-1}(q)-r\Phi^{-1}(p))/\sigma_r)\)
and the chain rule. The normalized gradient bound for
\(\nabla V_i\) is one, so dominated convergence and
differentiation under the expectation are valid. By
reflection, the angular derivative of
\(\Psi_i-\Psi_j\) on the ray is \(2|x|\partial_n\Psi_i\).
As \(t\to0\), \(\lambda\to\lambda_0\) and \(r\to\rho\),
its limit is
\[
 \frac{4z}{\sqrt{1-\rho^2}}\,
    \phi\left(\frac{V_i(\lambda_0 z\tau)-\rho V_i(z\tau)}
                    {\sqrt{1-\rho^2}}\right)
                       [\,\lambda_0 m(\lambda_0 z)-\rho m(z)\,].
                                                               \tag{OS9}
\]
This holds uniformly when the radial variable \(v=|x|^2/2\)
ranges over a length-one interval starting at
\(R=z^2/(2\alpha^2)\), since the scaled source locations
then converge uniformly to \(z\tau\). It also holds
uniformly on compact sets of limiting observation
correlations, by the explicit Gaussian representation.

If the bracket in (OS9) is negative, take the variation
that twists by \(\epsilon H_0(v-R)\).
Its first value derivative at zero vanishes by reflection
across each reference pair ray. The synthesized-score
contribution to its second derivative is
\[
 -\frac1{2\pi}\sum_{\text{rays }e}
    \int e^{-v} H_0(v-R)^2
            \partial_\theta(\Psi_i-\Psi_j)(x_e(v))\,dv ,
\]
where \(x_e(v)\) is the corresponding point on the pair
ray. This follows by twice differentiating the rotation
on each fixed circle and integrating by parts in the
angle. By (OS9) it is at least \(c e^{-R}\) for small \(t\).

The remaining Hessian contribution is
\(O(e^{-2R+CtR})\), which is \(o(e^{-R})\).
For this estimate the first variation in each indicator
is an angular jump measure of total Gaussian variation
\(O(e^{-R})\), supported on the same radial interval.
Its Mehler smoothing therefore obeys
\[
      |\dot u_i(x)|\le C e^{-R}\exp(C h\sqrt R\,|x|),
\]
using \(M_h(x,y)\le C\exp(C h|y||x|)\).
The Hessian entries of \(J_r\) at the simplex are
bounded by \(C\exp(Ct(|x|^2+|y|^2))\), by their
\(k_r/\phi(v)^2\) and \(k_r/(\phi(v)\phi(v'))\)
formulas and \(|v_i(x)|\le |q|+C h|x|\).
Use Cauchy–Schwarz on the two Gaussian marginals
and their exponential moments to get the claimed
\(O(e^{-2R+CtR})\) bound. All constants here may
depend on the fixed \(\rho\), \(z\), and the bump.
For differentiation at each fixed \(t\), differentiating
the Gaussian kernel in the finite source slab gives
the same domination with polynomial factors in the
observations. The probit gradient bound holds along the
entire twist and \(v_i(0)=q\) since all circular widths
are unchanged. Thus the second derivative is strictly
positive and small nonzero amplitudes give the required
ordinary balanced partitions. The ordinary stability is
strictly below the simplex value, again by the
equal-width angular comparison.

### The scaled-ray threshold

Writing \(\Phi\) and \(\phi\) for the scalar Gaussian
distribution and density, set
\[
 p(z)=\int_0^\infty \phi(v)\Phi(z+v/\sqrt3)\,dv,\qquad
 b(z)=\int_0^\infty v\phi(v)\Phi(z+v/\sqrt3)\,dv .
\]
Then \(m(z)=b(z)/I(p(z))\), where
\(I(p)=\phi(\Phi^{-1}(p))\). In fact cell \(i\) in
ray coordinates occupies \(v>0,\ u\ge -v/\sqrt3\).
Differentiating its shifted Gaussian probability
in the normal coordinate gives \(b(z)\).
Also \(p(0)=1/3\), \(p(z)\uparrow1/2\), and
\(m(z)\to1\).

The function \(m(z)\) is strictly increasing on
\([0,\infty)\). To check this, put \(q_z=\Phi^{-1}(p(z))\).
The scalar gradient bound gives \(m(z)\le1\), so
\[
 m'(z)=\frac{p'(z)}{I(p(z))}
                \left(\frac{b'(z)}{p'(z)}+q_z m(z)\right)
     \ \ge\ \frac{p'(z)}{I(p(z))}
                \left(\frac{b'(z)}{p'(z)}+q_z\right).
\]
Now \(p(z)\ge\Phi(z)/2\) gives
\(-q_z\le\Phi(-z)/(2I(1/3))\). On the other hand
\(M(z)=b'(z)/p'(z)\) is the mean of the positive
variable with density proportional to
\(\exp(-2v^2/3-zv/\sqrt3)\) on \(v>0\).
Its variance is at most its squared mean. Indeed if
\(S(v)\) is the survival function, the conditional
density of an excess \(w\) beyond \(v\), divided by
the unconditioned density of \(w\), is decreasing in
\(w\). This gives \(S(v+w)\le S(v)S(w)\) and hence
\(\mathbb E[v^2]\le2(\mathbb E v)^2\) by integration.
Thus \(-M'(z)/M(z)=\operatorname{Var}(v)/(\sqrt3M(z))
\le M(z)/\sqrt3\le M(0)/\sqrt3=1/\sqrt{2\pi}\).
By comparison \(-(\log\Phi(-z))'\ge\sqrt{2/\pi}\),
because the Gaussian tail hazard is increasing on
\([0,\infty)\). The latter follows from
\((\phi(z)/\Phi(-z))'=(\phi(z)/\Phi(-z))
(\phi(z)/\Phi(-z)-z)>0\) and the upper Mills bound.
Since \(M(0)=\sqrt{3/(2\pi)}>1/(4I(1/3))\), the ratio
\(M(z)/\Phi(-z)\) stays strictly above \(1/(2I(1/3))\).
The last strict inequality follows already from
\(I(1/3)>363/1000\) and \(\pi<22/7\) by squaring.
This proves \(m'(z)>0\).

For every \(z>0\), \(\lambda m(\lambda z)\) is strictly
increasing in \(\lambda\), is below \(\rho m(z)\) at
\(\lambda=\rho\), and is above it at \(\lambda=1\).
Let \(\lambda_z\) be the unique root of
\(\lambda_z m(\lambda_z z)=\rho m(z)\). This depends
continuously on \(z\), and \(\lambda_z\to\rho\) both
as \(z\downarrow0\) and as \(z\to\infty\), by the limits
of \(m\), uniformly for \(\lambda\in[\rho,1]\) in
each case. Hence \(\Lambda_*(\rho)=\max_{z>0}\lambda_z\)
is attained at a finite positive radius and lies in
\((\rho,1)\). A strictly negative scaled-ray response
exists exactly for \(\rho\le\lambda<\Lambda_*(\rho)\).
This is a threshold for the specified perturbation and
scale, not a proof of uniform comparison for observation
correlations above it.

Floating-point root solving and one-dimensional quadrature
give the following screening values. They are not certified
enclosures of the roots or the maximum.

| \(\rho\) | Estimated \(\Lambda_*(\rho)\) | Estimated maximizing \(z\) |
| --- | ---: | ---: |
| 0.786 | 0.801796842 | 0.957476 |
| 0.800 | 0.814895651 | 0.950278 |
| 0.850 | 0.861513639 | 0.925680 |
| 0.900 | 0.907891700 | 0.902666 |
| 0.950 | 0.954048329 | 0.881067 |

[Numerical threshold screen](explore_three_cell_borell_scaled_ray.py)

### A verified explicit obstruction band for the observation parameter

For \(39/50\le\rho<1\), one has the rigorous bound
\[
             \Lambda_*(\rho)>\rho+(1-\rho)/20 .
\]
In fact the scaled radius \(z=1\) works at
\(\lambda=\rho+(1-\rho)/20\). To check this, direct
one-dimensional Arb enclosures give \(m'(z)>3/40\)
throughout \(39/50\le z\le1\). The derivative formula
above, \(m\le1\), and monotonic decrease of \(p',b'\)
on \(z\ge0\) reduce this to six point bounds:
\[
 \begin{array}{lll}
 p(39/50)>\Phi(-19/125),&
 p'(39/50)<12/125,& b'(9/10)>47/1000,\\
 p(9/10)>\Phi(-1/8),&
 p'(9/10)<21/250,& b'(1)>203/5000.
 \end{array}
\]
On each of the intervals \([39/50,9/10]\),
\([9/10,1]\), use the lower bound on \(b'\) at the
right endpoint, the upper bound on \(p'\) and
\(|\Phi^{-1}(p)|\) at the left endpoint, and
\(I(p)\le\phi(0)<2/5\). Both results exceed \(3/40\).
The point bounds were verified by 8192 interval panels
on \([0,8]\) at 96-bit Arb precision. For lower bounds
the tail is nonnegative; for the two upper bounds on
\(p'\) it is at most \(\phi(0)\Phi(-8)\).
[Directed Arb checker](check_three_cell_borell_scaled_ray.py).

Finally
\[
 \begin{split}
 \rho m(1)-\lambda m(\lambda)
   &=\rho\,[m(1)-m(\lambda)]-(\lambda-\rho)m(\lambda)\\
   &>
    \left(\frac{39}{50}\frac{19}{20}\frac{3}{40}
                            -\frac1{20}\right)(1-\rho)
       =\frac{223}{40000}(1-\rho).
 \end{split}
\]
This certifies a nontrivial range of off-diagonal
observations with the strictly wrong late uniform value
ordering, throughout \(\rho\le\lambda\le\rho+(1-\rho)/20\),
by monotonicity of \(\lambda m(\lambda)\). This scope concerns
the interpolation functional and the late uniform ordering.
