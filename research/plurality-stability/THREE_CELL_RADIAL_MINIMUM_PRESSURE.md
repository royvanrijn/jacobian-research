# A radial cut bound for the fixed 0.95 AP7 projection

For a balanced planar three-cell partition \(A\), let \(p_i(t)\) be the
circular mass of cell \(i\) at squared radius \(2t\), and set
\(d\nu(t)=e^{-t}\,dt\). Write \(T\) for the regular three-sector simplex.
Use the fixed first physical AP7 probe \(\varphi\) at \(r_0=19/20\)
from [the aligned-pair comparison](THREE_CELL_SHARP_ALIGNED_PAIR.md), in the
normalization implemented by the individual projection checker. Thus
\(\beta_i=\int\varphi(t)(p_i(t)-1/3)\,d\nu(t)\), and \(\sum_i\beta_i=0\).

**RM1.** For every \(r\in[47499/50000,47501/50000]\), if
\(S_r(A)\ge S_r(T)\), then
\[
  -\frac{239}{2000}<\beta_i<\frac{43}{250}
  \quad(i=1,2,3),\qquad |\beta|<\frac{27}{125}.
\]
This excludes whole projection sectors without requiring radial profile
proximity, shape assumptions on the angular slices, or a right-contact
slope inequality. The region inside these bounds remains to be compared.

## Radial cut budget

Let \(K_r\) be the radial Markov kernel, symmetric with respect to \(\nu\),
and write \(d=1-r^2\) and \(\kappa=r^2/d\). Then
\[
 K_r(t,s)=d^{-1}e^{-\kappa(t+s)}
 I_0(2r\sqrt{ts}/d).
\]
At each pair of radii, the angular conditional kernel has uniform marginals,
so the agreement probability of a fixed label is at most \(\min(p(t),p(s))\).
Consequently, for a balanced cell with width \(p\),
\[
 S_r(A_i)\le \mathcal S_r^{\min}(p)
 :=\iint K_r(t,s)\min(p(t),p(s))\,d\nu(t)d\nu(s)
 =\tfrac13-D_r(p),
\qquad
 D_r(p):=\tfrac12\iint K_r(t,s)|p(t)-p(s)|\,d\nu(t)d\nu(s).
\]
The Borell halfspace bound on the other two labels implies
\(S_r(A_i)\ge\ell_r:=S_r(T)-2S_r(H)\), where \(H\) is a Gaussian halfspace
of mass \(1/3\). The existing radial flux checker proves
\(\ell_{r_0}>1/9+16563/100000\).

To transport the budget, set \(\Delta=1/50000\) and
\(\bar r=r_0+\Delta\). The derivative bound \(S_{\bar r}'(T)<2\)
is checked by the simplex slope formula. The halfspace derivative
satisfies \(2S_s'(H)\le 1/(\pi\sqrt{1-s^2})<2\) for \(0<s\le\bar r\).
Both derivatives are nonnegative, so \(|\ell_s'|\le2\) on the slab.
The layer-cake representation is
\[
 \mathcal S_s^{\min}(p)=\int_0^1 S_s(1_{\{p\ge u\}})\,du.
\]
For \(m_u=\nu\{p\ge u\}\), the Hermite series bounds the derivative
of the integrand by \(m_u(1-m_u)/(1-\bar r)\). Indeed,
\(n s^{n-1}\le\sum_{j=0}^{n-1}s^j\le(1-s)^{-1}\). Since
\(\int_0^1 m_u\,du=1/3\), integrating and applying Jensen yields
\[
 D_{r_0}(p)
 <
 C:=\frac13-\frac19-\frac{16563}{100000}
   +\Delta\left(2+\frac{2}{9(1-\bar r)}\right).
\]

The use of \(\min(p,q)\) can also be understood as the exact concave
envelope of the normalized, aligned single-label arc agreement on the full
width square. It is concave, majorizes agreement, and agrees with it at
the four corners. Each \((p,q)\) is a convex combination of those corners
with weight \(\min(p,q)\) at \((1,1)\). The other nonzero weights can be
\(|p-q|\) on the appropriate adjacent corner and \(1-\max(p,q)\) at
\((0,0)\). Every concave majorant must therefore dominate \(\min(p,q)\).
The proof below retains the radial coupling in this envelope.

The same obstruction holds with shared label widths. For \(p,q\in\Delta_3\)
and nonnegative label weights \(\lambda_i\), the concave envelope of weighted
normalized pair agreement is \(\sum_i\lambda_i\min(p_i,q_i)\), including when
agreement is optimized over the two angular assignments. This expression is
a concave majorant by the uniform angular marginals. To see the reverse
inequality, couple two pure labels with marginals \(p,q\) and put
\(\min(p_i,q_i)\) on each diagonal entry \(i,i\). The leftover row and column
masses have disjoint label supports, so they can be coupled off the diagonal.
At every pure pair the agreement is exactly its diagonal reward. Concavity
therefore forces any majorant to dominate the displayed value.

### A common coupling can saturate every pair

Suppose the range of a measurable width profile can be ordered so that
\(p_2\) and \(p_3\) are both nondecreasing. Then \(p_1=1-p_2-p_3\)
is nonincreasing in the same order. Take one uniform \(U\) on \([0,1]\)
and at every radius assign label 2 on \([0,p_2]\), label 3 on
\([1-p_3,1]\), and label 1 on the interval between them. Endpoint
choices have no effect. Every label interval is nested along the
order. Thus the probability that any pair of radii both has label
\(i\) is exactly \(\min(p_i(t),p_i(s))\). The coupling simultaneously
attains all diagonal bounds for every finite subset of radii and for
the full measurable profile.

Consequently, a relaxation that only adds common-coupling consistency
to the diagonal bounds has no additional loss on such profiles. This
conclusion applies when Gaussian balance is imposed on the given
marginals. The coupling requires no condition on the balance of a
realized pure radial assignment.

The [balanced 48-annulus trial at \(r=19/20\)](three_cell_shifted_midpoint_trial.json)
from [the shifted-midpoint comparison](THREE_CELL_SHIFTED_MIDPOINT.md)
has this nesting exactly. Sorting its integer rows by decreasing first
coordinate makes the second and third coordinates nondecreasing. The
checker verifies the order and all three balances in integer arithmetic.

## Antisymmetric flow certificate

Choose a bounded antisymmetric function \(A(t,s)=-A(s,t)\) with
\(|A|\le\lambda\), where \(\lambda\ge0\), and let
\(b(t)=\int K_{r_0}(t,s) A(t,s)\,d\nu(s)\).
The symmetry identity gives
\[
 \int b(t)(p(t)-1/3)\,d\nu(t)
 =\tfrac12\iint K_{r_0}(t,s)A(t,s)(p(t)-p(s))\,d\nu(t)d\nu(s)
 \le\lambda D_{r_0}(p).
\]
For a sign \(\sigma\in\{-1,1\}\) and constant price \(\xi\), put
\(R(t)=\sigma\varphi(t)-\xi-b(t)\). Balance and \(0\le p\le1\) give the
following bound on the entire admissible continuum.
\[
 \sigma\beta_i\le \lambda C+
 \int\max(2R(t)/3,-R(t)/3)\,d\nu(t).                 \tag{RM2}
\]
The flow charges differences of one underlying profile. Its divergence is
subtracted from the pointwise price before integrating.

## Directed replay

The [input](three_cell_radial_minimum_pressure.json) specifies two flows,
one for each sign. In \(x=\sqrt t\), use the piecewise-linear nonnegative
hat functions \(\psi_a(x)\) on the listed rational knots in \([0,5]\).
Extend the last hat as \(1\) and the other hats as \(0\) for \(x>5\).
For a rational antisymmetric matrix \((A_{ab})\), take
\[
 A(t,s)=\sum_{a,b}A_{ab}\psi_a(\sqrt t)\psi_b(\sqrt s).
\]
The hats form a partition of unity, so the entrywise capacity bound on
the matrix proves the required bound on \(A\).

Given \(t=x^2\), the \(K_{r_0}\) conditional law of \(s\) is a
Poisson mixture of \(\operatorname{Gamma}(n+1,d)\) with mean index
\(\kappa x^2\). This follows by expanding \(I_0\) in the radial kernel
and multiplying by \(d\nu(s)\). If \(N_x\) has that Poisson law and
\[
 c_{a,n}=\sum_b A_{ab}\mathbb E_{\operatorname{Gamma}(n+1,d)}
                              \psi_b(\sqrt s),
\]
then \(b(x^2)=\sum_a\psi_a(x)U_a(x)\) with
\(U_a(x)=\mathbb E[c_{a,N_x}]\). The gamma expectations require only
incomplete gamma differences at integer and half-integer shapes. In
particular, the first moment of \(\sqrt s\) on any segment is
\(d^{1/2}\Gamma(n+3/2)/\Gamma(n+1)\) times the corresponding probability
under \(\operatorname{Gamma}(n+3/2,d)\).

The [checker](check_three_cell_radial_minimum_pressure.py) encloses these
coefficients and the integrated price with Arb. For a sequence \(c\) with
forward differences \(\Delta c_n=c_{n+1}-c_n\), differentiation gives
\[
 U'_a(x)=2\kappa x\,\mathbb E[\Delta c_{a,N_x}],
 \qquad
 U''_a(x)=2\kappa\mathbb E[\Delta c_{a,N_x}]
       +4\kappa^2x^2\mathbb E[\Delta^2c_{a,N_x}].
\]
Interpolation of the neighboring \(U_a\) on each knot interval also
contributes the cross term \(2(U'_{a+1}-U'_a)/(x_{a+1}-x_a)\).
All three bounds use forward differences through the retained head and
the entrywise capacity for the tail. The common Poisson tail for
\(n\ge339\), \(x\le5\), is bounded by the mass at 339 with mean
\(25\kappa\), divided by \(1-25\kappa/340\).

On a subinterval of length \(h\) within a knot interval, suppose
\(|(R(x^2))''|\le M\). In the \(x\) variable the residual differs from
its linear interpolant by at most \(Mh^2/8\). The residual support
function \(y\mapsto\max(2y/3,-y/3)\) is convex and \(2/3\)-Lipschitz.
Thus its endpoints interpolate to an upper bound after adding \(Mh^2/12\).
The checker integrates the affine upper bound against \(2xe^{-x^2}\,dx\)
using its mass and first moment. On \(x>5\), Cauchy–Schwarz bounds the
probe integral by \(\|\varphi\|_2e^{-25/2}\), and capacity bounds the flow
integral by \(\lambda e^{-25}\).

Replay the following command from the repository root.

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_minimum_pressure.py

The upper endpoints of RM2 are below \(0.171772\) for \(\sigma=1\)
and \(0.119270\) for \(\sigma=-1\). The checker verifies the exact
rational bounds in RM1. Finally, the centered box with coordinate
bounds \([-0.1195,0.172]\) has vertices given by permutations of
\((-0.1195,-0.0525,0.172)\). Its squared norm is bounded by
\(0.0466205<0.216^2\), giving the final projection bound.

## A common-angular correction on three radii

Let \(p^1,p^2,p^3\in\Delta_3\) and \(w_{ab,i}\ge0\). For each label \(i\),
let \(m_i\) be the smallest of its three widths, and let \(a_i,b_i\) be
the two indices with the largest widths. Set \(v_i\) equal to the second
largest width minus \(m_i\), and \(T=\sum_i m_i\). The maximum reward of a
common coupling of three categorical labels \(X_a\) with these marginals is
\[
 V_w=\sum_i m_i\sum_{a<b}w_{ab,i}
  +\max_{\substack{0\le y_i\le v_i\\\sum_i y_i\le 1-T}}
                  \sum_i w_{a_i b_i,i}y_i .
\]
The remaining linear problem fills capacities in decreasing order of
reward.

For the upper bound, let \(\pi_{ab,i}\) be any pair diagonal mass.
Pairs containing an index where the minimum width is attained have
\(\pi_{ab,i}\le m_i\). Set \(y_i=(\pi_{a_i b_i,i}-m_i)_+\), so \(y_i\le
v_i\). With at most two positive entries, their selected pairs share a
radius. At that radius each \(y_i\le p_i^a-m_i\), giving the sum bound.
With three positive entries, the three selected pair events for distinct
labels are disjoint since every two selected pairs share a radius.
Their total mass is at most one, so subtracting \(T\) gives the sum bound.
For the lower bound, assign mass \(m_i\) to \(X_1=X_2=X_3=i\). The
residual marginals have mass \(1-T\) each. Make disjoint events of mass
\(y_i\), fixing \(X_{a_i}=X_{b_i}=i\) on each. At every radius this uses
at most the available residual mass of each label, and the unspecified
events can be filled from the remaining margins. This attains at least
the displayed reward. A pair-coupling bound therefore loses
\(\max(0,\sum_i v_i-(1-T))\) for equal unit weights. In particular,
if one selected label has \(v_i=0\), the bound cannot gain anything
since the other two selected pairs share a radius.

### Transfer to angular Mehler pairs

Set \(x_a=\sqrt{t_a}>0\), and assume the three \(x_a\) obey the triangle
inequalities. Then
\[
 v_a^{\rm phase}=\tfrac12(a_{ab}^{-1}+a_{ac}^{-1}-a_{bc}^{-1})\ge0,
 \qquad a_{ab}=\frac{2r x_a x_b}{1-r^2}.
\]
Take one uniform common phase and add independent real Gaussian jitters
of variances \(v_a^{\rm phase}\), reducing angles modulo \(2\pi\).
The \(a,b\) pair phase difference is wrapped \(N(0,1/a_{ab})\),
whose density relative to uniform circle measure is
\(\sqrt{2\pi a}\sum_{k\in\mathbb Z}e^{-a(\theta+2\pi k)^2/2}\).

For \(-\pi\le\theta\le\pi\) the \(k=0\) term is at most
\(e^{-a(1-\cos\theta)}\). The wrapped tail is at most
\(2e^{-a\pi^2/2}/(1-e^{-4\pi^2a})\). Since the von Mises unnormalized
density normalized at its peak is at least \(e^{-2a}\), its normalized
angular law dominates \(\delta_a\) times the wrapped law where
\[
 \delta_a=\left[\sqrt{2\pi a}\,e^{-a}I_0(a)
 \left(1+\frac{2e^{-a(\pi^2/2-2)}}{1-e^{-4\pi^2a}}\right)\right]^{-1}.
\]
For \(\delta=\min_{a<b}\delta_{a_{ab}}\), subtracting this common angular
coupling from all three normalized Mehler laws leaves nonnegative
remainders of mass \(1-\delta\) with uniform marginals after normalization.
On that part use the independent pair diagonal bound. Thus the loss
in the summed Mehler pair agreements compared to their individual
diagonal bound is at least
\[
 \delta\left[\sum_{a<b}\sum_i w_{ab,i}\min(p_i^a,p_i^b)-V_w\right].
\]
This loss can be substantial on cyclic widths. It vanishes identically
on the common-order annuli of the existing shifted-midpoint trial.

For equal rewards the frequently used cyclic example is the
one in [Angel and Spinka, Section 1](https://arxiv.org/abs/1903.00632).
On these widths \((1/2,1/2,0),(0,1/2,1/2),(1/2,0,1/2)\),
with \(r=.95\), \(x=(.9,1,1.1)\), and \(w_{ab,i}=K_r(t_a,t_b)\),
the checker verifies a common-coupling loss above \(.8433\).
For each pair its single common label is a half-circle in both
slices, so the independently aligned deficit from the diagonal
bound is \(\mathbb E|\theta|/(2\pi)\).
Expanding \(|\theta|\) in cosines and retaining odd orders through
43 gives an upper bound on the weighted sum of these pair deficits
below \(.1815\). Both numbers refer to the three fixed pairs,
with radial kernel weights and no radial probability factors.

For a measurable profile one can apply the bound to a triple
of independent radii, setting its loss to zero when the radius
triangle condition fails. Dividing the integrated bound by
three gives a valid contribution to the radial agreement
comparison. One may take the pointwise maximum of the
three independent angular losses summed together and this
new common-coupling bound before integrating. The two
bounds charge the same agreements, so they cannot be added.
On the nested trial above, even the common-angular correction
relative to the diagonal envelope vanishes.

### Common Gaussian phase for more than three radii

For \(N\ge2\) radii \(x_a>0\), the same angular transfer can use
correlated rather than independent Gaussian jitters. Put
\(D_{ab}=(1-r^2)/(2r x_ax_b)\) for \(a\ne b\), and \(D_{aa}=0\).
A real Gaussian vector has these increment variances exactly when
\[
             \Big(\sum_a x_a\Big)^2
                 \ \ge\ (N-1)\sum_a x_a^2 .                 \tag{RM3}
\]
To see this, its increment matrix must be conditionally negative
semidefinite. Conversely, if it is, the centered
matrix \(-PDP/2\), \(P=I-\mathbf1\mathbf1^{\mathsf T}/N\),
is positive semidefinite and supplies a covariance with the
required increments. For \(\sum_a c_a=0\) the quadratic form
of \(D\) is a positive constant times
\[
 \left(\sum_a c_a/x_a\right)^2-\sum_a(c_a/x_a)^2.
\]
Writing \(z_a=c_a/x_a\), the largest value of
\((\mathbf1\cdot z)^2/|z|^2\) on \(x^\perp\) is
\(N-(\sum_a x_a)^2/\sum_a x_a^2\) by orthogonal projection.
This proves (RM3), including equality where the covariance
may be singular.

Adding one independent uniform angle again yields uniform
marginals and the same wrapped-normal pair densities. With
\(\delta\) the minimum subcoupling coefficient over all pairs,
the common \(N\)-label coupling optimum supplies the loss
from the sum of pairwise diagonal bounds. It is the finite
linear program on the \(3^N\) joint label states with the
given width marginals. The ordered trial still saturates
this diagonal comparison even if all its rings can share a
categorical coupling at once. The Gaussian phase construction
gives a way to impose actual common angular probes for nearby
radii satisfying (RM3).


## A fixed positive AP7 halfspace through .970

Every balanced measurable width profile with some \(\beta_i\ge1/5\)
has aligned-arc deficit greater than \(3/10000\) throughout
\([.892,.970]\). The same bound holds for every partition with those
widths. The AP7 probe stays fixed at .950. This comparison places
no additional conditions on the other two labels.

Set \(\epsilon=3/10000\). If the aligned gain is at least
\(-\epsilon\), apply Borell's inequality to the other two aligned
cell indicators and the minimum radial comparison to label \(i\).
This gives
\[
  D_r(p_i)\le C_r+\epsilon,\qquad
  C_r=1/3-S_r(T)+2S_r(H),
\]
where \(H\) is a Gaussian halfspace of mass \(1/3\).
The simplex derivative is greater than \(1/(\pi\sqrt{1-r^2})\)
on this band. Its first term is
\(3\arccos(-r)/(2\pi^2\sqrt{1-r^2})\), and its second term is
positive. The halfspace derivative \(2S_r'(H)\) is at most
\(1/(\pi\sqrt{1-r^2})\) by the same Gaussian formula used above.
Therefore \(C_r\) decreases.

### Spectral transport of the radial cut

Let \(q\ge r\) and let \(L_n\) be the ordinary Laguerre polynomials
orthonormal in \(L^2(\nu)\). The level sets in the minimum-envelope
identity have radial Hermite eigenvalues \(r^{2n}\), hence
\[
\begin{aligned}
 D_r(p)-D_q(p)
 &=\sum_{n\ge1}(q^{2n}-r^{2n})
       \int_0^1\langle L_n,1_{\{p\ge v\}}\rangle_\nu^2\,dv\\
 &\ge\sum_{n=1}^{N}(q^{2n}-r^{2n})
                        |\langle L_n,p\rangle_\nu|^2 .
\end{aligned}
\]
The second line is Jensen's inequality and the identity
\(p=\int_0^1 1_{\{p\ge v\}}\,dv\). In particular \(D_q\le D_r\).

For a rate slab \([l,u]\) with \(u<q\), set \(N=40\),
\(\alpha_n=\langle\varphi,L_n\rangle_\nu\), and
\[
 e_N=\sqrt{2/9}\,
    \left\|\varphi-\sum_{n=0}^{N}\alpha_n L_n\right\|_{L^2(\nu)}.
\]
Gaussian balance and \(0\le p\le1\) give
\(\|p-1/3\|_2^2\le2/9\). The condition \(\beta_i\ge1/5\) then
gives \(\sum_{n=1}^N\alpha_n\langle L_n,p_i\rangle_\nu\ge1/5-e_N\).
The replay verifies \(e_N<1/5\). Weighted Cauchy–Schwarz gives
\[
 D_q(p_i)\le C_l+\epsilon-J_{u,q},\qquad
 J_{u,q}=
 \frac{(1/5-e_N)^2}
      {\displaystyle\sum_{n=1}^N\alpha_n^2/(q^{2n}-u^{2n})}.
\]
For \(u=q\) take \(J_{u,q}=0\). The two lower slabs below use
positive credit, so the flow can remain fixed at .950 while the
budget is transported to substantially lower correlations. The finite
coefficients and residual norm use exact Gaussian moments of
polynomials in \(\sqrt t\).

### The complete band

Take the same stored positive-sign flow and volume price as in (RM2).
Evaluate the divergence \(b_q\) using the radial kernel at \(q\).
The capacity remains \(\lambda=2.6967\). The corresponding
\(R_q=\varphi-\xi-b_q\) gives
\[
 \beta_i
 \le \lambda(C_l+\epsilon-J_{u,q})+
       \int\max(2R_q/3,-R_q/3)\,d\nu .
\]
The halfspace quantile satisfies \(|\Phi^{-1}(1/3)|>.4307\) by
the directed Gaussian-tail comparison. Integrating the halfspace
derivative in \(\theta=\arcsin r\) upper-bounds \(S_l(H)\) by
\[
 \tfrac19+\tfrac1{2\pi}\int_0^{\arcsin l}
                 \exp[-.4307^2/(1+\sin\theta)]\,d\theta.
\]
A monotone right sum with 4096 intervals encloses this integral.
The divergence replay uses the same Gamma hat integrals as above,
620 Poisson terms and 540 radial subdivisions per unit. It retains
the exact same ordinary profile and AP7 probe on every slab.

| Rate slab | Flow anchor \(q\) | Directed lower bound for \(J_{u,q}\) | Directed upper bound for \(\beta_i\) |
| --- | ---: | ---: | ---: |
| [.892,.910] | .950 | .01564429 | .19693152 |
| [.910,.929] | .950 | .00855510 | .19798070 |
| [.929,.950] | .950 | 0 | .19965368 |
| [.950,.955] | .955 | 0 | .18289735 |
| [.955,.960] | .960 | 0 | .18783525 |
| [.960,.965] | .965 | 0 | .19327112 |
| [.965,.970] | .970 | 0 | .19935179 |

Each row contradicts \(\beta_i\ge1/5\) under the hypothetical gain.
The bounds prove the stated continuous deficit over the whole halfspace.

The halfspace contains an ordinary balanced width profile outside the
D900 far triangle and outer cap. Fill the disk \(t\le\log(3/2)\)
with the third label and split the exterior into two halfwidth cells.
The directed probe integrals give \(\beta_3>.20886\) and D900
\(y\in(.15369,.15370)\). Thus the new condition adds width profiles
beyond both regions.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_minimum_pressure.py --positive-high-band


## A joint AP7 spread comparison

Every balanced width profile with AP7 spread \(\beta_{\max}-\beta_{\min}\ge.306\)
has aligned-arc deficit greater than \(.0003\) throughout \([.892,.970]\).
The same deficit holds for actual partitions with those widths.

Use the fixed .950 AP7 probe \(\varphi\). Write
\(\beta_i=\int \varphi (p_i-1/3)\,d\nu\) and select \(a,b\) for the
largest and smallest moments. Set \(\epsilon=.0003\). If the aligned
gain is at least \(-\epsilon\), the individual minimum radial envelope
and Borell comparison give the shared necessity
\[
 \sum_i\max(B_r,D_r(p_i))\le E_r,\qquad
 B_r=1/3-S_r(H),\quad E_r=1-S_r(T)+\epsilon .
\]
Indeed each individual aligned stability is at most
\(1/3-\max(B_r,D_r(p_i))\). In particular \(E_r-3B_r\ge0\).

For an anchor \(q\ge r\), take the stored positive and negative AP7
flows, with nonnegative scales \(\theta_a,\theta_b\). Denote their
scaled divergences by \(b_a,b_b\), their scaled capacities by \(w_a,w_b\),
and \(W=\max(w_a,w_b)\). With two real volume prices \(\xi_a,\xi_b\),
write \(R_a=\varphi-\xi_a-b_a\), \(R_b=-\varphi-\xi_b-b_b\).
The antisymmetric flow bound and pointwise simplex support give
\[
 \beta_a-\beta_b
 \le (w_a+w_b)B_r+W(E_r-3B_r)
    +\int \left[\max(R_a,R_b,0)-(R_a+R_b)/3\right]\,d\nu .
\]
For the cost bound use \(D_q(p_i)\le D_r(p_i)\) and
\(D_r(p_i)\le B_r+u_i\), with \(u_i=\max(B_r,D_r(p_i))-B_r\)
and \(\sum_i u_i\le E_r-3B_r\). The maximum uses the same width
triangle for both labels.

On \([.892,.970]\), both \(B_r\) and \(E_r-3B_r\) decrease.
For the second assertion, apply the simplex and halfspace derivatives:
\[
 \pi \exp(-a^2/(1+r))
  < \arccos(-r)
   + \frac{\arccos(r/2)}{2}\sqrt{\frac{1-r^2}{1-r^2/4}},
 \qquad a=|\Phi^{-1}(1/3)|.
\]
On each slab \([l,u]\), the replay bounds the left side at \(u\)
using \(a>.4307\). For the right side it evaluates the first term
at \(l\) and the remaining positive, decreasing term at \(u\).
Thus the slab uses
\(q=u\) for the divergence and \(l\) for both pieces of the budget.
In the expanded budget \(WE_l-(3W-w_a-w_b) B_l\) an upper
halfspace stability enclosure yields the required lower bound on
\(B_l\).

The pointwise pressure is convex in \((R_a,R_b)\), and its coordinate
derivatives lie in \([-1/3,2/3]\). Therefore a radial secant balance with
a separate error for each coefficient gives a pressure error bounded
by two thirds of the sum of those errors. Use the existing Gamma hats
and Poisson tail method for both divergences, in the same variable and
on the same radial panels. The volume prices and flow scales enter the
check as fixed rationals.

The exact packet contains dyadic flow scales and volume prices for
six slabs through .950 and sixteen equal slabs from .950 through .970.
The same two flow matrices are evaluated at each slab's right endpoint.
The directed spread upper is below .303738 on the six lower slabs
and below .305588 on the whole band.

An exact attained head with spread in \((.30804,.30806)\) has
\(\beta=(.19581464,-.08358076,-.11223388)\) to the indicated
precision. Its ordered D900 head has \(x\in(.28818,.28819)\),
\(y\in(.19881,.19882)\), and \(2x-y\in(.37754,.37755)\). Use three consecutive radial
intervals of equal Gaussian mass, and on each take width
\((15/16)\mathbf e_i+(1/16)(1/3,1/3,1/3)\) with the appropriate
label. It lies beyond the independent AP7 gates and D900 far
comparisons. It satisfies \(\max_i\beta_i<.20\) and \(\min_i\beta_i>-.1195\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_ap7_spread_pressure.py

[Directed replay](check_three_cell_ap7_spread_pressure.py)
· [Exact slab packet](three_cell_ap7_spread_pressure.json)


## Two tilted AP7 halfspaces below .920

Throughout \([.892,.920]\), every balanced width profile satisfying
either
\[
  \beta_{\max}\ge.1865,\qquad
  \tfrac12\beta_{\max}-\beta_{\min}\ge.211
\]
has aligned-arc deficit greater than \(.0003\). The same holds for
partitions with those widths.

For nonnegative \((A,B)\), replace the two phase prices in the
joint spread comparison by
\(R_a=A\varphi-\xi_a-b_a\) and \(R_b=-B\varphi-\xi_b-b_b\).
They support the objective \(A\beta_{\max}-B\beta_{\min}\).
The pointwise pressure retains the same expression
\(\max(R_a,R_b,0)-(R_a+R_b)/3\), and both flow terms use the same
shared cut budget. The radial interpolation uses
\((A+B)|\varphi''|\) in the sum of the coefficient curvature bounds.
The two fixed positive/negative flow matrices are evaluated at the
right endpoint of each slab. Their scales and the two volume prices
are the dyadic witnesses in the
[tilted input](three_cell_ap7_tilted_pressure.json).

| Rate slab | Directed upper for \(\beta_{\max}\) | Directed upper for \(\tfrac12\beta_{\max}-\beta_{\min}\) |
| --- | ---: | ---: |
| [.892,.900] | .185024189 | .210473361 |
| [.900,.910] | .185505224 | .210759141 |
| [.910,.920] | .185058215 | .210465567 |

The bounds apply under the hypothetical deficit at most \(.0003\).
They contradict the corresponding halfspace condition. The
first column uses one active flow after fitting the two scales.

Both halfspaces add attained heads. For the first take the disk
spectator from the .20 comparison and mix its width profile nine
parts to one with the constant balanced width. The resulting maximum
AP7 coordinate is approximately \(.18798205\), the spread is less
than \(.306\), and its D900 \(y\) lies in \((.13832,.13834)\).
It is outside the .20 halfspace and the original D900 outer regions.

The second witness is the exact balanced step profile on thirteen
contiguous survival-coordinate intervals in the new input.
Its AP7 head is approximately
\((.18564539,-.12015344,-.06549195)\).
The tilt exceeds \(.21297\), the maximum is below \(.1865\), and
the spread is below \(.306\). The mixing is greater than \(.1277\),
above the [near-pure caps](THREE_CELL_NEAR_PURE_RADIAL_BAND.md).
Its D900 \(y<.21035\), and its maximal .970
[wider-annulus price shift](THREE_CELL_D900_BINARY_ANNULUS.md)
is below \(-.00354\), below the required \(-.0032\) gate. This last
claim checks every label order. If \(\lambda,\xi\) are the recorded
price coefficients, the shift has its largest value at the
largest \(x\) and largest \(y\), since \(\lambda\ge\xi\ge0\).
These maxima use distinct labels of the witness. The tilt therefore
excludes profiles beyond the positive tier, spread and annular
comparisons.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_ap7_spread_pressure.py --tilted-lower-band
