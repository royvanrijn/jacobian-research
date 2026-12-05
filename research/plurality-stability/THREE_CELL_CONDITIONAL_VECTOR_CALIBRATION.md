# Conditional affine-score calibration of the hidden square

Fix \(0<r<1\). Condition the private Gaussian signals in (CPQ6)
on the shared latent \(Z=z\), and put \(X=\mu+\sigma W\),
\(\mu=\sqrt r\,z\), \(\sigma=\sqrt{1-r}\), \(W\sim N(0,I_2)\).
Use the same assignment \(f\) for all conditional quantities
\[
 v_i=\mathbb E_z f_i(X),\quad u_i=\mathbb E_z[|X|^2 f_i(X)],
 \quad s_i=\mathbb E_z[|X|^4 f_i(X)],\quad
 m_i=\mathbb E_z[W f_i(X)] .
\]
The complete vector \(m_i\) is a score jet,
\(m_i=\sigma\nabla_z v_i/\sqrt r\).
The conditional hidden square is
\(2(\sum_i v_i s_i-\sum_i u_i^2)\).
These are the same mass and radial first moments used in (CPQ6).
[Latent hidden square (CPQ6)](THREE_CELL_POSITIVE_DILATION_PAIR_CALIBRATION.md)

## A finite priced envelope from the covariance support

Let \(B\) be a centered three-by-two matrix of rank two with
rows \(b_i\) normalized to
\(\operatorname{tr}(BB^{\mathsf T})=1\).
Use the affine winner partition \(g\) for the linear scores
\(b_i\cdot W-\lambda_i\) with prescribed masses \(v_i\).
When the masses are positive the unique centered balancing
prices exist, as in the proof of (VC5a). These masses are
positive at every latent point of an ordinary balanced
partition because the conditional Gaussian density is strictly
positive. The centered support deficit is
\[
 L_B=C_v(BB^{\mathsf T})-\sum_i b_i\cdot m_i
    =\mathbb E_z\sum_i[(b_i\cdot W-\lambda_i)(g_i-f_i)]\ge0 .
\]
The price terms cancel by the exact vector \(v\).
The covariance identity (VC6) applies to \(C_v(BB^{\mathsf T})\)
at three labels, with the full unequal-mass initial slope
and the positive perimeter integral retained.
[Prescribed-mass covariance identity (VC6)](NEGATIVE_VOTING_COVARIANCE.md)

In physical \(X\) coordinates the three affine cells have a
common apex \(p\). Put
\[
 k_B=\frac{2\min_{i<j}|b_i-b_j|}{\pi\sigma},\qquad
 I_B(z)=\int_0^\infty(R+|p|)^8
              \exp[-(R-|\mu-p|)^2/(2\sigma^2)]\,dR,\qquad
 \Delta v=\max_i v_i-\min_i v_i .
\]
Then
\[
 \sum_i v_i s_i\ \ge\
   \sum_i v_i\,\mathbb E_z[|X|^4g_i(X)]
    -2\Delta v\sqrt{\frac{3 I_B(z)L_B}{2\pi k_B\sigma^2}} .
                                                               \tag{VM1}
\]
To see this, at \(x\) let \(i\) be the affine winner and
write \(R=|x-p|\). If \(x\) is at angular depth \(\zeta\)
from the nearest of the three active rays of \(g\), its
score gap to any competing \(j\) is at least \(k_B R\zeta\).
Indeed the opening of each affine cell is less than \(\pi\).
The angles from \(x-p\) to the two bounding rays are each at
least \(\zeta\), and each is at most \(\pi-\zeta\).
The normal gap to the supporting line of either ray is
therefore at least \(R\sin\zeta\ge 2R\zeta/\pi\), and the
coefficient is \(|b_i-b_j|/\sigma\).
For a multiplier \(\tau>0\), subtract \(\tau\) times the
linear deficit. The possible additional fourth-moment loss
at \(x\) is at most
\[
            (\Delta v(R+|p|)^4-\tau k_B R\zeta)_+ .
\]
At fixed \(R\) there are six one-sided angular pieces, one
at each end of the three sectors. On each, integrate the
upper bound in \(\zeta\) out to infinity. The extended
triangular integral has value
\((\Delta v)^2(R+|p|)^8/(2\tau k_B R)\).
The planar conditional density at radius \(R\) from \(p\) is
bounded above by
\((2\pi\sigma^2)^{-1}
 e^{-(R-|\mu-p|)^2/(2\sigma^2)}\).
Together with the factor \(R\) in the area element this bounds
the expected fourth-moment correction by
\(3(\Delta v)^2 I_B(z)/(2\pi k_B\sigma^2\tau)\).
Add \(\tau L_B\) and minimize over \(\tau>0\), including
zero-term cases by limits. This proves (VM1).
One may instead integrate the exact pointwise lower envelope
with the same prices and the three conditional linear scores.

For the conditional data of the reference simplex take
\(b_i=c_i/\sqrt3\), where \(c_i\) are the reference bisectors.
Then \(BB^{\mathsf T}=Q_*\), the mass-balancing prices realize
\(g=t\) in physical coordinates, \(p=0\), and \(L_B=0\).
Thus (VM1) and the associated hidden-square bound are exact
at the simplex at each latent point, including unequal
conditionally realized masses. Equivalently, if the full
conditional mass and vector first moments are those of \(t\),
the labeling is exposed: the nonnegative score deficit
against \(t\) has zero integral and the reference score
winner is strict almost everywhere. Hence \(f=t\) under
the conditional law. The radial-only relaxation lacks
this exposure property.

One can also keep the reference \(t\) fixed for all
conditional masses \(v\). In this case use
\(L_z=\sum_i c_i\cdot\mathbb E_z[X(t_i-f_i)]\).
The angular gap is at least
\((9/(2\pi))|x|\zeta\) because
\(\sqrt3\sin\zeta\ge9\zeta/(2\pi)\) on \([0,\pi/3]\).
The same argument gives the explicit bound
\[
 \sum_i v_i s_i\ \ge\ \sum_i v_i s_i^T
   -2\Delta v\sqrt{\frac{L_z}{3\sigma^2}
       \int_0^\infty R^8 e^{-(R-|\mu|)^2/(2\sigma^2)}\,dR}.
                                                               \tag{VM2}
\]
Equality at \(t\) follows directly. Both (VM1) and (VM2)
are alternatives to the calibrated lower bound (CPQ6).

## Sharpness requires a nonsmooth dependence on the moment data

At a fixed \(z\) with \(v_i^T\ne v_j^T\), no finite
quartic priced support using just the exact masses, radial
first moments and complete vector first moments is
sharp at \(t\). If it were sharp, the reference \(i/j\)
ray would be a tie of the two polynomial costs. Their
difference along that ray has the form
\((v_i^T-v_j^T)s^4+\alpha s^2+\beta s+\gamma\).
Continuity of the polynomial and the exact attainment
throughout both neighboring sectors force this difference
to vanish along an interval, impossible since the quartic
coefficient is nonzero. Unequal conditional masses occur
generically in \(z\): each conditional pair difference is a
real-analytic function, and it is nonzero somewhere by
taking the Gaussian mean far into one sector.

There is also a quantitative obstruction. On a compact
positive-length segment of the forward reference ray for
\(i,j\), take coordinates \((s,t)\) with \(i\) above the ray.
Let \(\rho(s,t)\) be the smooth positive conditional density,
and \(\rho_\gamma(s,t)\) the ordinary Gaussian density.
Choose a smooth nonnegative bump \(w(s)\) supported in the
interior of the segment, positive on an open interval.
Use the four functions
\[
  \psi_0(s)=1,\quad\psi_1(s)=s,\quad\psi_2(s)=s^2,\quad
  \psi_3(s)=\rho_\gamma(s,0)/\rho(s,0).
\]
In the weighted inner product \(w(s)\rho(s,0)ds\),
subtract the projection of \(s^4\) on their span, and
multiply by \(w\) to get \(b(s)\).
The four functions are independent and \(s^4\) is not in
their span, since the nonconstant Gaussian density ratio
is the exponential of a quadratic with nonzero leading
coefficient. Vanishing on an interval would extend
holomorphically and contradict its growth on a real or
imaginary direction. In particular
\(\int s^4 b(s)\rho(s,0)\,ds>0\).

Replace the pair ray in the segment by the normal graph
\[
      t=\epsilon b(s)+\sum_{k=0}^3 c_k(\epsilon)w(s)\psi_k(s)
                         =:g_\epsilon(s).
\]
Keep the other label and the exterior fixed. For sufficiently
small amplitudes the modified strip stays in the two
reference sectors and gives an ordinary partition.
The four constraints on label \(i\) are exact preservation
of its conditional mass, longitudinal vector first moment,
radial first moment, and ordinary Gaussian mass.
Their Jacobian in \(c_k\) at zero is the negative Gram
matrix of \(\psi_k\) in \(w\rho(s,0)ds\), because the
corresponding integrands restricted to the ray are
\(\psi_k\rho(s,0)\). Hence the implicit function theorem
gives \(c_k(\epsilon)=O(\epsilon^2)\). The same four
constraints for label \(j\) then hold by the two-label
transfer identity. The normal first moment of label \(i\)
changes by
\[
 -\int\int_0^{g_\epsilon(s)}t\rho(s,t)\,dt\,ds
   =-\tfrac12\epsilon^2\int b(s)^2\rho(s,0)\,ds+O(\epsilon^3).
\]
The other normal moment changes oppositely. The weighted
fourth moment changes by
\[
 -(v_i^T-v_j^T)\epsilon\int s^4 b(s)\rho(s,0)\,ds
                         +O(\epsilon^2).
\]
Choose the sign of \(\epsilon\) to make its leading term
negative. All retained conditional data differ from the
reference by only \(O(\epsilon^2)\), and the ordinary
Gaussian balance is exact. Thus a locally Lipschitz bound
in just these data cannot be sharp at \(t\) over all
ordinary balanced assignments. The square-root loss in
(VM2) has the sharp local exponent. This obstruction is
conditional at the fixed \(z\) and does not concern
stationarity or value contact of the constructed family.

## Exact integrated cancellation of the conditional fourth moment

The pointwise obstruction above does not survive retaining the
complete common latent field. Let \(d=1-r^2\), and use
\(v=T_{\sqrt r}f\), \(u=T_{\sqrt r}(|x|^2 f)\) and
\(s=T_{\sqrt r}(|x|^4 f)\) as label vectors over \(z\).
The second-order operator
\[
  \mathcal D_r=r|z|^2+2(1-r)+2(1-r)z\cdot\nabla
                       +\frac{(1-r)^2}{r}\Delta
\]
satisfies \(u=\mathcal D_rv\) and \(s=\mathcal D_ru\).
Both formulas follow by differentiating the same conditional
Gaussian integral, first using the source \(f\), then using
\(|x|^2f\). With Gaussian adjoints,
\[
 \mathcal D_r^*-\mathcal D_r
       =\frac d r\bigl(|z|^2-2-2z\cdot\nabla\bigr).
\]
Indeed \((z\cdot\nabla)^*=|z|^2-2-z\cdot\nabla\) and
\(\Delta^*-\Delta=|z|^2-2-2z\cdot\nabla\).
The resulting cancellation in the integrated hidden square is
\[
 \begin{split}
 \mathbb E_r[G(a-b)^2]
 &=2(\langle v,\mathcal D_r u\rangle-\langle u,u\rangle)\\
 &=\frac{2d}{r}\int
      u\cdot\big[(|z|^2-2)v-2(z\cdot\nabla)v\big]\,d\gamma_2(z).
                                                               \tag{VM3}
 \end{split}
\]
Here \(a=|X|^2,\ b=|Y|^2\), \(G=f(X)\cdot f(Y)\).
The formula uses the shared conditional masses, radial first
moments and complete vector score jet. No conditional fourth
moment or pointwise lower relaxation remains. The integration
by parts is legitimate because every derivative involved is a
Gaussian conditional expectation of a polynomial times a
bounded indicator. For the source \(|x|^2f\) it has at most
polynomial growth in \(z\). Gaussian cutoffs then remove all
boundary terms. The identity concerns a common assignment
on the entire latent Gaussian plane.

The other completed-square probes have related exact formulas.
Write \(p_i=\mathbb E_z[X f_i(X)]\),
\(q_i=\mathbb E_z[|X|^2 X f_i(X)]\), and
\(K_i=\mathbb E_z[XX^{\mathsf T} f_i(X)]\).
Conditional independence gives
\(J_r(f)=2\int\sum_i p_i\cdot q_i\,d\gamma_2\).
Use \(p_i=\sqrt r\,z v_i+(1-r)\nabla v_i/\sqrt r\) and
the same expression with \(u_i\) for \(q_i\). Integrate
the gradient of \(u_i\) by parts and substitute \(u=\mathcal D_rv\)
to get
\[
 J_r(f)=2\int u\cdot\left[(1+r)|z|^2v+\frac d r(z\cdot\nabla)v-u\right]
                                                     \,d\gamma_2 .
                                                               \tag{VM4}
\]
For \(P_r(f)\) defined in (CPQ1), expand its polynomial
and use \(\mathbb E_r[G(X\cdot Y)^2]=\int\sum_i\|K_i\|_F^2\).
Then
\[
 P_r(f)=\mathbb E_r[G(a-b)^2]+2\|u\|_2^2
             +2\sum_i\int\|K_i\|_F^2d\gamma_2-2J_r(f).
                                                               \tag{VM5}
\]
Equivalently the sum of the \(J_r,P_r\) terms in (CPQ2) is
\[
 \begin{split}
 &\int u\cdot\left[
       \frac{r^2}{(1-r)^2}|z|^2v
       +\frac{1+r}{1-r}(z\cdot\nabla)v+\frac{2r}{d}v\right]\,d\gamma_2\\
 &\hspace{12mm}-\frac{r(1+r+r^2)}{d^2}\|u\|_2^2
             -\frac{r^2}{d^2}\sum_i\int\|K_i\|_F^2\,d\gamma_2 .
                                                               \tag{VM6}
 \end{split}
\]
It retains negative curvature in the measured second tensor.
[Completed square (CPQ1–CPQ2)](THREE_CELL_POSITIVE_DILATION_PAIR_CALIBRATION.md#a-completed-square-for-the-mixed-dilation-probe)

For the full dilation scalar a further equivalent reduction
needs only \(v,u,\nabla v\). Let \(\mathcal L=z_1\partial_{z_2}
-z_2\partial_{z_1}\) and write \(\Lambda=2\beta\cdot d_{\rm flux}\)
for an actual maximizing partition. For an arbitrary fixed
assignment use instead
\(\Lambda=\partial_\lambda S_r(\lambda A)|_{\lambda=1}\).
The volume polynomial of (DC6), denoted by \(\mathscr D_r(f)\)
for such an arbitrary assignment, satisfies
\[
 \begin{split}
 \mathscr D_r(f)={}&4S_r(f)-\Lambda-\|\mathcal L v\|_2^2\\
  &+\int u\cdot\left[
       \frac{r^2}{(1-r)^2}|z|^2v
       +\frac{1+r}{1-r}(z\cdot\nabla)v
       +\frac{2(2r-1)}{1-r}v\right]\,d\gamma_2
           -\frac{r}{(1-r)^2}\|u\|_2^2 .                  \tag{VM7}
 \end{split}
\]
In fact the rotational term of (DP3) is \(\|\mathcal L v\|_2^2\).
Its isotropic part is
\(r\mathcal W'_r/2-\mathcal W_r+4S_r-\Lambda\).
Since \(\mathcal W_r=2\langle v,u\rangle\), Hermite
orthogonality at fixed \(f\) gives
\(r\mathcal W'_r/2=\langle u,(z\cdot\nabla-\Delta)v\rangle\).
Eliminating \(\Delta v\) by \(u=\mathcal D_rv\) proves
(VM7). At an actual maximizing partition
\(\mathscr D_r(f)=\mathcal A_b\).
The same latent profile gives the value, slope and stationary pressure.
\(S_r=\|v\|_2^2\), \(r S'_r=\|\nabla v\|_2^2\), and
\(d_{\rm flux}=\int(2v-u)\,d\gamma_2\).
These identities represent the pair moment probes in terms of
lower moments. The resulting shared profile functionals still
need an upper bound at actual contacts.
[Isotropic and angular split (DP3)](THREE_CELL_DILATION_PAIR_MOMENT_OBSTRUCTION.md#an-exact-mixed-probe-for-actual-assignments)

## Two latent diagnostics at \(r=.905\)

Use the inner-wide ring templates of the shared polar pilot,
with radial profile \((a,-a/2,-a/2)\).
The diagnostic minimizes the same sampled fourth moment
over allocations of the same conditional atoms. The two
comparisons retain, respectively, the label masses and
radial first moments, and those same moments together
with both vector first moments. The reference's vector
entry is exact for this sampled model by exposure.

| Latent point | Amplitude | Sampled hidden square | Radial moment lower value | Full vector lower value |
|---|---:|---:|---:|---:|
| \((1,0)\) | \(0\) | .744441 | .728979 | .744441 |
| \((1,0)\) | .01 | .746045 | .731614 | .745912 |
| \((1,0)\) | .15 | .751111 | .717061 | .744380 |
| \((.9,.45)\) | \(0\) | .702184 | .594423 | .702184 |
| \((.9,.45)\) | .01 | .705338 | .595102 | .703001 |
| \((.9,.45)\) | .15 | .664769 | .457348 | .643341 |

These floating-point diagnostics concern the two displayed latent points.
The wide template retains a lower conditional hidden square
than the reference at the second point even after using the
full vector data. The directional covariance support is thus
a compatible constraint and calibration. Full contact exclusion
needs a joint upper comparison across the latent law and the
actual maximizing constraints.

A separate floating-point common-latent check compares the
direct conditional integrals with (VM3), (VM4) and (VM7).
Use a 96-point tensor Gaussian rule in the latent coordinates
and common polar quadrature for the conditional scores. For
the simplex and amplitude .15 inner-wide template, respectively,
the direct integrated hidden squares were \(1.27807269\) and
\(1.25064046\), and the (VM3) values were \(1.27806819\) and
\(1.25063653\). The (VM4) discrepancies were below \(2.4\cdot10^{-7}\).
For the volume polynomial the direct values were approximately
\(.0000176\) and \(.0821446\), and the (VM7) values were
\(.0001163\) and \(.0822449\). The simplex volume polynomial
is zero exactly. The roughly \(10^{-4}\) volume discrepancy
measures the larger cancellation error in this quadrature,
and is not a bound for a contact certificate.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_conditional_vector_moments.py

[Conditional moment experiment](experiment_three_cell_conditional_vector_moments.py)## Signed dilation cancellation with the measured radial head

For the cyclic decomposition \(f=Pf+H\), denote the
noncyclic score by \(v_H=T_{\sqrt r}H\). Let \(N=z\cdot\nabla-\Delta\)
be the Hermite number operator, \(\kappa=r+r^{-1}\), and
\[
  Y=\|Nv_H\|_2^2,\qquad A=Nv_H,\qquad L=\Delta v_H .
\]
The two score fields \(A,L\) can be expressed from
\(v_H,u_H=\mathcal D_r v_H\) and its vector score jet, as
in (VM7). The polarized dilation formula in (CDE6), or
(AH1) for the radial affine field, is exactly
\[
 \mathscr D_r(H)=\|A\|_2^2+\|L\|_2^2+\kappa\langle A,L\rangle .
\]
Indeed the two factors in (AH1) are \(N+r^{-1}\Delta\)
and \(N+r\Delta\). This formula is algebraic on the same
field and needs no stationarity of \(H\).
In the circular creation basis at Hermite degree \(n\),
the angular frequency is \(m\) and the squared coefficient
of \(\Delta\) is \(n^2-m^2\). The images under \(\Delta\)
of different basis elements are orthogonal whenever the
coefficient is nonzero. Thus
\(\|A\|_2^2-\|L\|_2^2=\|\mathcal L v_H\|_2^2\).
Consequently the exact slack of the earlier norm bound is
\[
 (2+\kappa)Y-\mathscr D_r(H)
   =\left(1+\frac{\kappa}{2}\right)\|\mathcal L v_H\|_2^2
                         +\frac{\kappa}{2}\|A-L\|_2^2 .
                                                               \tag{VM8}
\]
The angular charge is additive to the independently
available part of the second norm in the circularly
invariant block. It uses the actual angular weights of
\(H\), including those constrained in (CH8).
[Affine score identity (AH1)](THREE_CELL_DILATION_SHARED_AFFINE_TEST.md#all-affine-gram-entries-on-one-hermite-profile)
[Shared two-probe and angular budgets (CH1), (CH8)](THREE_CELL_CYCLIC_RADIAL_HEAD.md)

For this radial block, write \(h_j\) for the three-vector
coefficient of \(v_H\) at the \(j\)-th ordinary Laguerre
polynomial \(L_j(|z|^2/2)\). The constant coefficient is
zero by balance. Let \(d_j=jh_j\), \(d_0=0\).
The Laguerre identity \(\Delta L_j=-2jL_{j-1}\) shows
that the radial part of \(A-L\) has coefficients
\(2(d_j+d_{j+1})\) for \(j\ge0\).
For a CH probe \(g_i\) write \(g_{ij}\) for its
coefficient at \(L_j\). With \(N_0=48\), define
\[
 \ell_{ik}=\sum_{j=k+1}^{N_0}(-1)^{j-k-1}\frac{g_{ij}}{j},
 \quad 0\le k<N_0,\qquad
 \mathcal G_{ii'}=\sum_{k=0}^{N_0-1}\ell_{ik}\ell_{i'k}.
\]
Recursively recover \(d_j\) from \(d_0=0\) and the sequence
\(d_k+d_{k+1}\) to get
\[
    \beta_i=\sum_{j=1}^{N_0} g_{ij} h_j
            =\sum_{k=0}^{N_0-1}\ell_{ik}(d_k+d_{k+1}).
\]
The lift \(g\mapsto\ell\) is invertible on finite sequences,
so \(\mathcal G\) is positive definite by independence of
the original probes. Projection in the lifted two-probe
Gram, followed by (VM8), gives
\[
 \mathscr D_r(H)\le (2+\kappa)Y
   -\left(1+\frac{\kappa}{2}\right)\|\mathcal L v_H\|_2^2
   -2\kappa\sum_{\ell=1}^3
         \beta_{\cdot,\ell}^{\mathsf T}\mathcal G^{-1}
                            \beta_{\cdot,\ell}.
                                                               \tag{VM9}
\]
The dual lift uses exactly the measured \(\beta\) and
the same norm already present in (VM8), eliminating any tail-cross charge. In particular one may
subtract both terms in (VM9) from a bound obtained by
multiplying the upper-anchor moment majorant for \(Y\)
by \(2+\kappa\), while keeping the same anchor measure.

At \(r=181/200\) the directed test gives
\(2\kappa G\succ9.95\,\mathcal G\), where \(G\) is the
original CH Gram matrix. Thus the last term subtracted
in (VM9) is at least \(9.95C(r,\beta)\) for every
direction of the measured head.
The same matrix comparison with coefficient \(9.7\) holds throughout
\([.90,.91]\). A directed interval computation bisects the closed
correlation band until all 463 retained intervals verify the two
positive pivots. It uses the two fixed physical probes at every rate.
The exact signed radial dilation form is
\(8\sum_j|d_j|^2-4\kappa\sum_j d_j\cdot d_{j+1}\).
Restricted to the smoothed two-probe span it is at most
\(3.73\) times the squared norm. Bound (VM9) also applies to fields with an unmeasured radial residual.

On the ordinary inner-wide amplitude .15 ring probe,
the radial coefficients of \(v_H\) are
\(.15r^j[L_{j-1}(-\log(2/3))-L_j(-\log(2/3))]\)
times \((1,-1/2,-1/2)\) for \(j\ge1\).
The CH projection retains energy \(.00902890\) and
the last term of (VM9) subtracts more than \(.5262\).
For that component the earlier coarse dilation bound is
about \(.93696\) and the exact signed dilation is about \(.029016\). The directed radial replay uses
150 coefficients and a Parseval tail bound. These numbers measure the joint correction on the same
off-contact shape as in the latent diagnostic. The upper bound on
full dilation at an actual contact remains open.

    .venv/bin/python -B research/plurality-stability/check_three_cell_latent_dilation_head.py

[Directed radial cancellation constants](check_three_cell_latent_dilation_head.py)
