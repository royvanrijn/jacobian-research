# Full radial row and balance-priced tilted moments

The ordinary balance functional is continuous in the full
sharp-arc row norm at every positive interior correlation.
An inverse-radius lower row gives a finite centered Gram
projection beyond \(1/\sqrt2\). The conditional tilt bounds
can also retain ordinary balance and modal orthogonality using
linear prices. These statements concern the independently
aligned-arc bound.

## An inverse-radius row

Let \(d=1-\rho^2\), \(\kappa=\rho^2/d\), \(x=\sqrt t\), and
\(\gamma=2\rho/d\). Use \(J\) for the radial row of (GH3) with
the sharp angular coefficient (SP4). Put
\(b=\sqrt\kappa\,x\). For \(b\ge2\),
\[
                  J(x^2)\ge\frac{1}{30b}.                     \tag{FR1}
\]
Indeed, the folded signed density for \(M_{2m}-P_{2m}\) is
\(2-9v\) until \(v=1/3\), then \(-1\) until \(v=1/2\).
It has total mass zero. Its sign changes at \(v=2/9\),
where the squared cosine is less than \(3/5\). On
\([0,1/(5b)]\), its mass is at least \(31/(100b)\), since
\[
             \frac2{5b}-\frac9{50b^2}\ge\frac{31}{100b}.
\]
The squared cosine there is at least \(1-\pi^2/(25b^2)\).
Pair the positive mass outside the smaller interval
with an equal amount of negative mass first. Each such pair
has nonnegative contribution by monotonicity of the cosine. The remaining
mass on the small interval can be paired with negative mass
whose squared cosine is at most \(3/5\). Hence
\[
 M_{2m}-P_{2m}\ge
 \frac{31}{100b}\left[
    \left(1-\frac{\pi^2}{25b^2}\right)^m-(3/5)^m
 \right].
\]
The coefficient of \(M_{2m}-P_{2m}\) in (GH3) is
\(\frac14 e^{-b^2}(\gamma^2 d x^2)^m m!/(2m)!\).
Here \(\gamma^2 d x^2=4b^2\) and
\(m!/(2m)!\ge 1/(4^m m!)\).
Summing and dropping the other nonnegative terms gives
\[
 J(x^2)\ge
 \frac{31}{400b}\big[e^{-\pi^2/25}-e^{-2b^2/5}\big]
 \ge \frac1{30b}.
\]
The constant is checked at \(b=2\). Near zero the first
positive row term is a positive multiple of \(x e^{-\kappa x^2}\).
Together these bounds give \(\int J^{-1}d\nu<\infty\)
at every fixed \(0<\rho<1\). On a compact correlation band one
can choose the two bounds uniformly.
[Sharp angular row](THREE_CELL_SHARP_POSITIVE_ARC_ENVELOPE.md)
· [Row normalization (GH3)](THREE_CELL_GLOBAL_SCALAR_THROUGH_HALF.md)
· [The special case (JR5)](THREE_CELL_JOINT_RADIAL_DUAL.md)

## Centering in the full row norm

Set \(y=\sqrt{t/d}\) and \(k=\rho^2\). Divide the form by \(d\)
as in the [two-tilt comparison](THREE_CELL_HIGHER_ORDER_CONDITIONAL_SHIFT.md).
The balance measure becomes \(dn=2y e^{-(1-k)y^2}dy\).
For a slab \([l,u]\), define the lower row \(W\) by using
\(yQ_l(y)e^{-k y^2}/4\) for \(y<R\), with the corrected
positive polynomial from the left endpoint. For \(y\ge R\)
use \(c/y\), where \(c=(30u)^{-1}\) and \(lR\ge2\).
The latter is valid by (FR1) since \(b=\rho y\).
The ordinary balance vector in \(L^2(W\,dn)\) is \(1/W\).
The kernel feature of index \(n\), before weighting, is
\(y^n e^{-k y^2}/W\).

Thus the moments used for the centered Gram matrix are
\[
 I_{m,j}=\int_0^\infty y^m e^{-jk y^2}\frac{dn}{W},
 \qquad j=0,1,2 .
\]
For \(k_n\) the upper finite kernel coefficients, its entries are
\[
 \sqrt{k_m k_n}\left(I_{m+n,2}
                -\frac{I_{m,1}I_{n,1}}{I_{0,0}}\right).
\]
The interior densities of \(I_{m,j}\) are
\(8y^m e^{-[1+(j-2)k]y^2}/Q_l(y)\).
Directed Hermite interpolation on a bounded interval
allows either sign of the interior exponent. An interval
straddling zero uses the larger of the two exponential upper
bounds at the panel endpoints for the fourth-derivative error.
The exterior integral is exactly
\[
 \frac{\Gamma((m+3)/2,\,[1+(j-1)k]R^2)}
      {c[1+(j-1)k]^{(m+3)/2}} .
\]
All three exterior exponents are positive for \(k<1\).

The old full corrected row bounds the omitted positive features
with coefficient \(\tau<2\). For a hypothetical adverse profile,
the finite upper kernel is at least \(2-\tau\) times the full
corrected row norm and hence times the lower row norm. This is
the implication needed for both the terminal norm test and the
modal decomposition. Removing the old integrability restriction
therefore does not require extending the exponential-polynomial
row to infinity.
[Hybrid quadrature at three quarters](check_three_cell_restricted_profile_rho75.py)

The same lower row supplies an all-interior-rate trace bound
if needed for longer spectral expansions. In the unscaled
variable let \(X=2/\sqrt\kappa\) and
\(\eta=1+2\kappa\). The \(n\)-th trace term on \(x\ge X\)
is bounded by
\[
 \frac{30\sqrt\kappa}{2d}\,
 \frac{M_n+P_n}{n!}\gamma^n
 \frac{\Gamma(n+3/2)}{\eta^{n+3/2}} .
\]
This follows by integrating \(2x^{2n+2}e^{-\eta x^2}\)
after applying (FR1). The coefficient bound
\(M_n+P_n\le (8/3)\sqrt{2/(\pi n)}\) and
\(\Gamma(n+3/2)/n!\le\sqrt{n+1}\) give a geometric tail
with ratio \(\gamma/\eta=2\rho/(1+\rho^2)<1\).
On \(x\le X\), retaining \(J\ge q_0x e^{-\kappa x^2}/(4d)\)
gives a trace bound \(8X(\gamma X^2)^n/(q_0 n!)\).
The current replay uses the sharper existing trace bound
on its tested slabs.

## First-tilt gain without the normalized-mean bound

For the first tilt let \(R_1=\mathbb E|z|^2\),
\(m=|\mathbb Ez|\), and let \(R_1\le M\), \(m\le m_*\).
For \(V>0\) put \(s=m/\sqrt V\). The identities in (CC6)
apart from its \(\chi\) bound give
\[
 R_1\le M_s=\min(M,m_*^2(1+s^{-2})),\qquad
 m\le m_s=\min(m_*,s\sqrt{M/(1+s^2)}).
\]
At \(s=0\) use \(M_0=M\). The inherited gain bound (CC7)
decreases with either \(R_1\) or \(m\) on the checked range
\(m_*<\sqrt{2/3}/2\). For each contrast coordinate \(v\in[0,1]\)
the positive Taylor bound depends on \(s\) through
\((s-u_* v)^2\) with \(u_*\ge0\). If \(M>m_*^2\), set
\(L=\max(u_*,m_*/\sqrt{M-m_*^2})\).
For \(s\ge L\), the mean bound is constant, the raw-moment
bound is nonincreasing, and the square is nondecreasing.
The entire half-line is covered by subdividing \([0,L]\)
and using its endpoint for the tail. For \(M\le m_*^2\),
split at \(L=u_*\), and on the tail use \(R_1\le M\),
\(m\le\sqrt M\), and the smallest possible square, attained
at \(s=L\). Directed rounding enlarges \(L\) if needed.
A profile with \(V=0\) is constant because the tilt has
positive density, and ordinary balance fixes that constant.
The absolute mean bound still comes from the projected
trial and its residual. It can be capped by \(\sqrt{R_1}\)
without (CC6).
[First-tilt gain formulas](THREE_CELL_CONDITIONAL_CENTRAL_SHIFT_BOOTSTRAP.md)

The trial \(\phi\) has unit norm in \(L^2(W\,dn)\) and
has the form \(\phi=(e^{-ky^2}P-c_0)/(W\sqrt N)\), where
\(N>0\), \(P\) is the trial polynomial, and \(c_0\) is its
balance correction. The first-tilt raw trial integral on
\(y\ge R\) is thus the integral of
\(2y^4e^{-y^2}(e^{-ky^2}P-c_0)^2/(c^2N\Gamma(3/2))\).
Use \((a-b)^2\le2a^2+2b^2\) and
\(|P(y)|\le P_{\mathrm{abs}}(R)(y/R)^{\deg P}\) there.
The exterior density ratio for the first tilt is
\(y^2e^{-ky^2}/(c\Gamma(3/2))\) and decreases beyond
\(R\) when \(kR^2\ge1\). The checker verifies that its
endpoint is below the interior density-ratio bound.

## Higher-tilt bounds with balance and the modal trial

Write \(z=A\phi v+r\), where \(v\) is a unit label direction,
\(r\) is orthogonal to \(\phi v\) in the row norm,
\(\|r\|_W\le Ah\), and \(A\le A_*\) from the signed
clipping estimate. Then
\[
 \int z\,dn=0,\qquad
 \int W\phi(v\cdot z)\,dn=A,\qquad
 \int W|z|^2dn\le A^2(1+h^2).
\]
Let \(dm_j=2y^{j+1}e^{-y^2}dy/\Gamma(1+j/2)\)
and \(R_j=\int |z|^2dm_j\).
Choose \(\lambda,\sigma\ge0\) and \(\xi\in\mathbb R\).
Use the norm budget at price \(\lambda\), modal
orthogonality at price \(2\sigma A\), and ordinary balance
at price \(\xi A\). Replacing the label simplex by its
circumball of radius \(a_*=\sqrt{2/3}\) gives
\[
 \begin{split}
 R_j\le{}&
 A_*^2\max(0,\lambda(1+h^2)-2\sigma)\\
 &+\int_0^\infty
 \max_{0\le q\le a_*}
 \left[\left(\frac{dm_j}{dy}-\lambda W\frac{dn}{dy}\right)q^2
       +A_*\left|2\sigma\phi W\frac{dn}{dy}+\xi\frac{dn}{dy}\right|q
 \right]dy .                                                  \tag{FR2}
 \end{split}
\]
Indeed after adding the two equalities the quadratic constant
is \(A^2(\lambda(1+h^2)-2\sigma)\), bounded by the first
line. Maximizing over the ball makes the linear term
nonnegative and nondecreasing in \(A\). The remaining scalar
maximum is at the endpoint or, for a concave quadratic, its
interior vertex. Using the triangle instead would retain
additional label information. With a linear price vector \(b\)
and a scalar quadratic coefficient \(a\), replace
\(z\) by \(p-(1/3,1/3,1/3)\). The pointwise objective becomes
\(a\sum_i p_i^2+b\cdot p-a/3-\frac13\sum_i b_i\).
For \(a\ge0\) the maximum is at a vertex. For \(a<0\)
the unique maximizer has \(p_i=(b_i-\tau)_+/(-2a)\),
with \(\tau\) chosen to give \(\sum_i p_i=1\). Sorting the
three \(b_i\) and testing the three active sizes computes
the value exactly. A nonnegative weighted sum of tilts
can be treated by replacing \(dm_j/dy\) with the corresponding
weighted density in the same pointwise support calculation.

The priced integral is evaluated on \([0,R]\) by writing
its quadratic coefficient and its signed linear coefficient
as Gaussian-weighted polynomials. On each panel, interpolate
these coefficients linearly and charge each second-derivative
error by its supremum times the squared panel width divided
by eight. Convexity of the support in the two coefficients
bounds the integral of the interpolated support by the
average of its endpoint values times the panel width.
On the exterior, drop the row penalty. There
\(\int|\phi|W\,dn\le(\int W\,dn)^{1/2}\)
by unit normalization. The tilt mass, balance mass and
row mass have explicit incomplete gamma bounds.
The optimizer proposing the three prices is only used to
choose rational numbers. The replay uses the retained
rational prices and directed upper bounds.

Use the simultaneous quartic comparison (SR21)–(SR22). It
retains the odd quartic terms at degrees \(1,3,5,7,9\) by
allocating parts of degrees six, eight and ten to the seventh
and ninth terms. For each of these odd orders \(j\ge3\), the
integrated coefficient in units \(C=\rho d/(2\pi)\) is
\[
 g_j^{\rm scale}
 =
 \frac{4\rho^{j-1}\Gamma(1+j/2)^2}{\pi j!}
       \sum_{a=0}^{(j-1)/2}\frac{\binom ja}{(j-2a)^2}.
\]
The sum comes from the cosine-power expansion and
\(\int_0^1(1-2v)\cos(m\pi v)\,dv=4/(m\pi)^2\) for odd \(m\).
The degree-\(j\) term pays for
\(C g_j^{\rm scale}(2/3-R_j)\operatorname{Var}_{\mu_j}(p)\).
These terms for \(j=3,5,7,9\) are disjoint from the
linear negative and positive reserves in the first-tilt gain.
They leave degree two available for its separate phase variance.
[Simultaneous tilted quartic reserves](THREE_CELL_SHARP_SCALAR_REMAINDERS.md#simultaneous-tilted-quartic-reserves)
Each update retains the larger of its previous gain and
the rounded directed lower gain. The terminal norm
test for each correlation in a retained slab is strict.


## Directed comparison through \(442/625\)

The retained cover uses 25 adjoining slabs from \(1763/2500\)
to \(442/625=0.7072\). The previous
[weighted-tilt certificate](THREE_CELL_HIGHER_ORDER_CONDITIONAL_SHIFT.md)
supplies the comparison up to \(1763/2500\). The slab
\([28283/40000,14143/20000]\) contains \(1/\sqrt2\);
its upper centered norm is below \(1.993231\).
The largest upper norm on the continuous cover is below
\(1.998916\). The same checker also certifies the isolated
rate \(177/250=0.708\), with an upper norm below \(1.996510\).
All norms include the omitted positive feature trace.

The strict radial comparison forces constant circular masses
at equality. The circular comparison at constant masses gives
three equal sectors, and the same planar reduction as in the
two-tilt comparison gives unrestricted value and uniqueness
in every dimension \(d\ge2\). The same fixed-rate voting transfer
then gives the balanced low-influence ternary plurality comparison
at the covered rates.
[Gaussian-to-discrete transfer](THREE_CELL_HIGHER_ORDER_CONDITIONAL_SHIFT.md#voting-consequence)

The checker uses 224 modes, 96 row coefficients, 512 Hermite panels
on \([0,17]\), 64 angular directions and 128 amplitude
bins. The priced scalar support uses 1024 panels.
The output reports the exact union of the checked intervals.
The exploratory support with label-direction projection
caps stalled at \(0.710\). The first stage at \(0.715\)
requires stronger signed clipping at the present amplitude cap.
The aligned-arc comparison remains a lower-correlation
route.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_full_row_tilts.py --verify --workers 12
~~~

[Checker](check_three_cell_full_row_tilts.py)
· [Directed receipt](three_cell_full_row_tilts_verification.json.xz)

## Direction-dependent support on the triangle

Use the notation of (FR2) and put \(b_*=\sqrt{2/3}\). Orient
the centered label triangle \(\mathcal K\) so its vertices are
\(b_* e_0,b_* e_{2\pi/3},b_* e_{-2\pi/3}\), where
\(e_\theta=(\cos\theta,\sin\theta)\). For \(B\ge0\), define
\[
  H(a,B,\theta)=\max_{z\in\mathcal K}
             \left(a|z|^2+B\,e_\theta\cdot z\right).
\]
Permutations allow the modal direction to be chosen in
\(0\le\theta\le\pi/3\). On that interval \(H\) is nonincreasing
in \(\theta\). For \(a\ge0\), the maximum is at the vertex
\(b_*e_0\) and equals \(a b_*^2+B b_*\cos\theta\).
For \(a<0\), completion of the square gives
\[
 H(a,B,\theta)
 =-\frac{B^2}{4a}
       +a\,\operatorname{dist}\left(-\frac{B}{2a}e_\theta,\mathcal K\right)^2 .
\]
Write \(u=-B/(2a)\) and \(\eta=\pi/3-\theta\).
The projection of \(ue_\theta\) is itself if
\(u\cos\eta\le b_*/2\). Otherwise the closest point lies
on the side with outward normal \(e_{\pi/3}\) or at its
endpoint \(b_*e_0\). The orthogonal projection onto that side
has signed tangential coordinate \(u\sin\eta\) toward this
endpoint, which is on the side when \(u\sin\eta\le\sqrt3 b_*/2\).
In the vertex case the vector from \(b_*e_0\) to \(ue_\theta\)
lies in the cone generated by the outward normals to the two
adjacent sides. Thus the distance is, respectively,
\[
 0,\qquad
 u\cos\eta-b_*/2,\qquad
 \sqrt{u^2+b_*^2-2u b_*\cos\theta}.
\]
Each expression is nondecreasing in \(\theta\) on its
region and they coincide at transitions. This proves the claimed
monotonicity and gives an explicit support calculation.

For a signed coefficient \(B\), reverse the direction when
\(B<0\). The reversed direction is equivalent under a label
permutation to angle \(\pi/3-\theta\) in the fundamental sector.
Thus for a bin \([\theta_-,\theta_+]\) the largest support is
at \(\theta_-\) if \(B\ge0\) and at \(\pi/3-\theta_+\) with
coefficient \(-B\) if \(B<0\). The support is nondecreasing in
\(B\ge0\), because a cyclic permutation gives an equal-norm
point with nonnegative projection whenever a point has negative
projection. The signed linear coefficient of (FR2) can therefore
use the bin's certified upper amplitude after choosing its sign.
The constant contribution to (FR2) uses the same upper amplitude.
The eight groups in the checker each take the largest signed
clipping cap among eight consecutive fine directions. Prices
are independent between the eight groups, so the valid upper
bound is the maximum of the eight priced bounds.

Linear interpolation of the coefficients gives an upper integral
enclosure by convexity of the support. A second-derivative error
\(\epsilon_a\) in the quadratic coefficient costs at most
\(b_*^2\epsilon_a\) and an error \(\epsilon_B\) in the
signed linear coefficient costs at most \(b_*\epsilon_B\).
The exterior bound is unchanged from (FR2). If an interval
test cannot place the projection in a particular region, the
checker allows the unconstrained maximum over the whole plane
or the supporting line, whichever is justified by the inequalities
it could certify. The circumball estimate and the triangle estimate
apply to the same moment, so the checker retains their minimum.
The odd tilt gains are then updated as before. No positive
Taylor reserves have been added to the higher-tilt gain.

The directed terminal comparisons are as follows.

| Correlations | Upper centered norm |
| --- | ---: |
| \([442/625,28289/40000]\) | \(1.997981\) |
| \(\{1417/2000\}\) | \(1.997621\) |
| \([709/1000,141801/200000]\) | \(1.998229\) |

The preceding strict radial comparison and equality argument apply
throughout each of these slabs. The first slab adjoins the continuous
cover through \(442/625\). The triangle certificate alone does not
cover the gaps between the three displayed subsets.

At \(0.710\), the circumball version with matched grouping stalled
at stage four. The triangle version stalled at stage five.
At \(0.715\), expanding the checked initial amplitude bracket to
\(1/2\) allowed the clipping and moment stages to proceed. The gain
updates stalled at stage seven. At the final triangle iteration,
the upper bound on the fifth raw moment was below \(0.414\) at
\(0.710\) and \(0.435\) at \(0.715\), compared with \(0.469\)
and \(0.492\) from circumball support for the same stages. These
are support bounds under the modal hypotheses, not examples of
adverse radial profiles. In both tests the improvement was too
small to initiate a further first-tilt gain.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_full_row_triangle_support.py --verify research/plurality-stability/three_cell_full_row_triangle_support_verification.json.xz --workers 3
~~~

[Checker](check_three_cell_full_row_triangle_support.py)
· [Directed receipt](three_cell_full_row_triangle_support_verification.json.xz)

## An ordinary-balance bound on the leading mode

The approximate leading mode of the centered finite radial kernel has the form
\[
  \varphi(y)=\frac{e^{-ky^2}P(y)-c}{\sqrt N\,W(y)},
  \qquad
  \|\varphi\|_{L^2(W,dn)}=1,\qquad
  \int\varphi\,dn=0.
\]
Write \(z=A\varphi v+r\), where \(A\ge0\), \(v\in{\bf1}^{\perp}\)
is a unit vector, and \(r\) is orthogonal to the scalar mode in
each coordinate. Then
\[
 A v_i=\int W\varphi z_i\,dn
       =\frac1{\sqrt N}\int B z_i\,dn,\qquad B=e^{-ky^2}P(y).
\]
The second equality uses ordinary balance to cancel \(c\).

For every pair of real prices \(\theta_+,\theta_-\), the bounds
\(0\le p_i\le1\) and \(\int(p_i-1/3)\,dn=0\) give
\[
 \begin{split}
 A v_i&\le U=\frac1{\sqrt N}\int\left[(B-\theta_+)_+-
                        \frac{B-\theta_+}{3}\right]dn,\\
 -A v_i&\le L=\frac1{\sqrt N}\int\left[(\theta_--B)_+-
                        \frac{\theta_--B}{3}\right]dn .
 \end{split}
 \tag{FR3}
\]
The numerically preferred prices are the top and bottom third
quantiles of \(B\) under \(dn\). The bounds are valid at every
choice of prices. For example, the first inequality follows by
maximizing \((B-\theta_+)p_i\) pointwise over \(0\le p_i\le1\).
Balance supplies the constant term.

For the exact quantile prices, the entire attainable centered
modal vector is the intersection of \([-L,U]^3\) with the
zero-sum plane. Assign the largest, middle and smallest thirds
of \(B\) to three labels, splitting any level set of positive
mass as needed. This realizes \((U,L-U,-L)\) and its permutations.
Ordering the thirds gives \(U/2\le L\le2U\), so the intersection
is the convex hull of these permutations. Feasible profiles
are closed under convex combinations. In particular
\(A\le\min(U/v_1,L/(-v_3))\) is the exact radial bound in a
fixed ordered unit direction under these coordinate constraints.

Apply the coordinate bounds to the support of the vector
\(\alpha=A v\) in direction \(v\). Sort \(v_1\ge v_2\ge v_3\) and use
\(\sum_i\alpha_i=0\). Then
\[
 A=\sum_i v_i\alpha_i
     =(v_1-v_2)\alpha_1+(v_2-v_3)(-\alpha_3)
     \le (v_1-v_2)U+(v_2-v_3)L.
\]
Using the original angular bin \(\theta\in[0,\pi/3]\), this is
\[
 A\le \frac{3U}{\sqrt6}\cos\theta
          +\frac{2L-U}{\sqrt2}\sin\theta.                       \tag{FR4}
\]
The maximum over a closed angular bin is bounded by the endpoint
formula if the derivative has a definite sign there, and otherwise
by the Euclidean norm of the two trigonometric coefficients.
Replacing \(U,L\) by their separate directed upper bounds preserves
the support inequality because both label differences are
nonnegative.

The checker evaluates the two price integrals on 1,024 equal
panels in \([0,6]\), merging consecutive panels whenever each
positive-part integrand has the same affine branch. The trial term
then integrates as a sum of incomplete gamma moments since
\(e^{-ky^2}dn = 2ye^{-y^2}dy\).
An interval enclosure bounds the integrand on the remaining
crossing panels. Beyond 6, the checker uses absolute polynomial
coefficients and incomplete gamma moments to bound the absolute
trial integral, together with the exact remaining \(dn\) mass for
the price term. It uses no numerical quadrature assertion about
the chosen prices. The initial directed cap for each angular bin
is the upward-rounded bound (FR4). The inherited signed clipping
can decrease it. The largest resulting amplitude bound is passed
to the higher-tilt priced support calculations.

The affine gamma moments and the quantile dual involve the same
rescaled measure as the original modal decomposition. In
particular, that measure is \(dn=2y e^{-(1-k)y^2}dy\), whose total
mass is \(1/(1-k)\). Ordinary balance is with respect to the
normalized version of this measure. Its normalization cancels
from both coordinate price identities.


### Directed cover through \(7087/10000\)

The ordinary-balance modal cap yields a complete 16-slab cover of
\([442/625,7087/10000]\). Every slab reaches a strict centered
spectral upper bound below \(1.999\). The largest retained upper
enclosure is \(1.998975344133\). Combined with the preceding
full-row interval, this establishes unrestricted simplex optimality
and uniqueness for all \(0<\rho\le7087/10000\). The strict radial
comparison leaves only the equal circular-mass case, where equality
in the existing angular comparison gives a single common simplex
rotation. It uses no right-contact or stationarity assumption.

[Directed checker](check_three_cell_balanced_modal_tilts.py)
· [Retained receipt](three_cell_balanced_modal_tilts_verification.json.xz)

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_balanced_modal_tilts.py --verify --workers 6
```

The gap between angular compatibility and the modal bootstrap
remains open. A floating-point radial probe at amplitude \(A=1/4\)
and angle \(\pi/3\) can place all sampled points outside the cube
\(\max_i|p_i-1/3|\le1/20\), while fitting ordinary balance, modal
projection, and the residual budget numerically at \(0.710\) and
\(0.715\). The sampled residual ratios were about \(0.2795\)
and \(0.2610\), below the respective stage-four bounds
\(0.2952\) and \(0.3234\). This concerns a clipped cube-only
lower bound and the stated modal constraints. It does not show
that the full angular loss vanishes.

## An additional joint clipping price

There is a stronger conditional clipping calculation retaining the
radial balance functional as well as modal orthogonality. For
\(A>0\), shift the reference to
\[
    Y_{\sigma,\xi}
          =A\big((1+\sigma)\varphi v+\xi/W\big),
    \qquad \xi\in{\bf1}^{\perp}.
\]
Ordinary balance gives \(\int r\,dn=0\), so \(r\) is orthogonal
to \(\xi/W\) in the row norm. The scalar mode is balanced, so the two
added terms \(\sigma\varphi v\) and \(\xi/W\) are also orthogonal.
Expanding the squared distance to this reference and replacing \(z\)
pointwise by its nearest point in the label triangle gives
\[
 \frac{\|r\|_W^2}{A^2}\ge
     \int W\,\frac{\operatorname{dist}(Y_{\sigma,\xi},
                  \Delta_3-p_*)^2}{A^2}\,dn
       -\sigma^2-\|\xi\|^2\int W^{-1}\,dn.                      \tag{FR5}
\]
The right side is nondecreasing in \(A\) for each fixed pair of
prices. Indeed, divide \(Y_{\sigma,\xi}\) by \(A\) and view the
distances as distances to the decreasing sets
\(A^{-1}(\Delta_3-p_*)\). Thus a witness at a fixed test amplitude
excludes every larger amplitude if its lower bound exceeds the
known \(H^2\). The full-row balance norm already computed for the
Gram projection is the final integral in (FR5).

An exploratory directed calculation at \(\rho=0.715\) used
supporting planes to the simplex distance and integrated their
polynomial coefficients by incomplete gamma moments. It reduced
the initial amplitude cap from about \(0.333\) to \(0.290\).
The first-tilt gain reached \(0.5335\) after 27 updates before
the conditional improvement stalled. The retained interval uses
(FR3)–(FR4) alone. The extra support costs in (FR5) are an
available refinement of the amplitude bound.

## Two-mode projection at three quarters

At \(\rho=3/4\) the initial full-row comparison has a genuine
one-mode obstruction in its centered radial majorant. With the
first-tilt gain \(12/25\) and all higher gains zero, the finite
Gram compressed away from the leading trial has a Rayleigh
quotient above \(2.538\). The two-dimensional section below has every Rayleigh quotient
above \(2.53\), so no one-dimensional removal can make the
finite majorant subcritical.

Two physical trial directions suffice to make the complementary
block subcritical. Let \(C\) be the column map for the retained
centered radial features in \(L^2(W\,dn)\), so \(G=C^{\mathsf T}C\).
Let \(U\) have two dyadic coefficient-space columns and put
\(Q=U^{\mathsf T}GU\). The Gram of the features after projecting
off the span of \(CU\) is
\[
 G_{\rm comp}=G-GUQ^{-1}U^{\mathsf T}G.
\]
It is positive semidefinite and its top eigenvalue equals the norm
of the corresponding compressed finite positive operator on the
physical radial space. The checker verifies \(Q\succ0\) and
\((33/20)I-G_{\rm comp}\succ0\) by directed \(LDL^{\mathsf T}\).
The omitted positive operator has norm less than \(0.039645\),
so the complementary norm including this tail is below \(1.69\).
This gives a positive margin against the adverse threshold \(2\).

For a diagonal dyadic proposal \(D\) to the top eigenvalues,
the finite cross block has norm at most
\[
 \left(\frac{\operatorname{tr}[(GU-UD)^{\mathsf T}
                                       G(GU-UD)]}
                  {\det Q/\operatorname{tr}Q}\right)^{1/2}
 <0.00343 .
\]
Indeed \(C(GU-UD)\) is the action of the finite operator on
\(CU\) after subtracting a vector in its span, and
\(\det Q/\operatorname{tr}Q\le\lambda_{\min}(Q)\).
The cross block contributed by the omitted operator can also
be bounded by its norm. The retained dyadic directions
and values serve only as trial data.

Thus at \(3/4\) the initial bootstrap can use a certified
two-dimensional adverse radial space for each centered label
direction. A terminal comparison still requires coupled clipping
and new reserves on these two modal amplitudes. At \(0.72\) the
one-mode comparison with the combined balance and triangle
bounds reaches the gain iteration, where the proposed first
gain remains below \(0.349\) against the seed \(0.48\).
These diagnostics concern the radial comparison, with no claimed
extension of global optimality to either rate.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_full_row_two_modes.py --verify
~~~

[Two-mode checker](check_three_cell_full_row_two_modes.py)
· [Directed receipt](three_cell_full_row_two_modes_verification.json)

## A degree-two phase gain for small modal amplitudes

The exact triangle support can be combined with the ordinary-balance
cap. Write \(U\) and \(L\) for the upper bounds on a modal coordinate
and its negative, respectively, from the two scalar prices in the
balanced comparison. In the sorted representative direction, the
largest coordinate \(v_1=2\cos\theta/\sqrt6\) decreases on
\([0,\pi/3]\). The magnitude of the smallest coordinate
\(-v_3=\cos\theta/\sqrt6+\sin\theta/\sqrt2\) increases.
Since \(-L\le Av_i\le U\) for every \(i\), a fine bin
\([\theta_-,\theta_+]\) gives the amplitude cap
\[
 A\le \min\left\{
     \frac{U}{2\cos(\theta_+)/\sqrt6},
     \frac{L}{\cos(\theta_-)/\sqrt6+\sin(\theta_-)/\sqrt2}
     \right\}.
\]
The combined checker takes the minimum with the ordinary-balance
support cap. It also retains any sharper bound from signed clipping.

The even slack \(N_2\) in (JR1) is disjoint from the retained odd
tilts and the positive first-tilt slack. Let \(P_0\) subtract the
mean in \(L^2(\mu_2)\), \(k_2=2\pi\), and use \(z=A\phi v+r\)
with \(\|r\|_W\le Ah\) as in (FR2). Define
\[
 s=\|P_0\phi\|_{L^2(\mu_2)},\qquad
 B=\left\|\frac{d\mu_2}{W\,dn}\right\|_\infty,\qquad
 b=\left(\int \phi^2
              \min\{k_2^2 A_*^2\phi^2/4,4\}\,d\mu_2\right)^{1/2},
\]
where \(A_*\) is the upper amplitude on the hypothetical adverse
profiles. Then
\[
 \left(\sum_i\|P_0 e^{ik_2 z_i}\|_{L^2(\mu_2)}^2\right)^{1/2}
 \ge Ak_2(s-h\sqrt B-b)_+ .
\]
Indeed, changing \(z\) to \(A\phi v\) costs at most
\(k_2\|r\|_{L^2(\mu_2)}\le Ak_2h\sqrt B\).
Expanding each remaining phase to first order costs at most \(Ak_2 b\)
by \(|e^{ix}-1-ix|\le \min\{x^2/2,2|x|\}\) and \(\sum_i v_i^2=1\).
The centered linear terms have combined norm \(Ak_2 s\).
Also \(\operatorname{Var}_{\mu_2}(p)\le A^2(s+h\sqrt B)^2\).
Consequently a new valid gain is
\[
 N_2\ge
 \rho\pi
 \left(\frac{(s-h\sqrt B-b)_+}{s+h\sqrt B}\right)^2
 \operatorname{Var}_{\mu_2}(p).
\]
The fraction increases with \(s\) and decreases with \(h\sqrt B\)
and \(b\). If its denominator vanishes, use zero as the gain.

The checker evaluates \(s\) from a lower enclosure on the second
moment and an upper enclosure on the absolute mean. The bounded
panel integrals use \(y\phi\), which is regular at the origin.
With the lower row from (FR2), the ratio in \(B\) equals
\(4y/Q_l(y)\) up to the comparison radius and
\(y^3e^{-ky^2}/c\) on the exterior. The checker verifies that
the exterior ratio decreases. The normalization \(\int\phi^2W\,dn=1\)
then gives upper bounds on the omitted mean and Taylor error.
When the resulting gain is at least \(1/10\), the next stage retains
\(1/10\) as the coefficient of the degree-two variance.

At \(\rho=71/100\), the odd-only calculation stalls with a norm upper
bound above two. With the even correction, the 63rd gain update
has \(A_*\le493010349/10240000000\) and \(h<0.113332\).
The directed degree-two gain bound exceeds \(0.180265\). Retaining
\(1/10\) then gives a strict terminal norm below \(1.997054\),
which proves unrestricted balanced simplex optimality and uniqueness
at \(71/100\) by the same equality and dimension reduction as above.
The combined calculation at \(143/200\) stalls before the degree-two
bound applies. Its proposed first-tilt gain is \(0.4154\), below the
retained seed \(0.48\), even after the higher-tilt moment bounds improve.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_balanced_triangle_tilts.py --verify
~~~

[Checker](check_three_cell_balanced_triangle_tilts.py)
· [Directed receipt](three_cell_balanced_triangle_tilts_verification.json.xz)

## The optimized angular reserve in modal coordinates

The angular penalty (GAC22) can be used in the terminal radial
test without requiring the whole circular mass profile to lie
inside the balanced cube. Use the cube of half-width
\(\epsilon=1/20\), the pair coercivity \(1/10\), and
\(K_0=1.530546\) from GAC8. Set \(\zeta=1+K_0\rho/4\).
The normalized angular radial tilt \(m\) has density
\(2\zeta^{3/2}y^2e^{-\zeta y^2}/\Gamma(3/2)\) in the scaled
coordinate \(t=(1-\rho^2)y^2\). Its separable coefficient is
\(C_K=\pi\rho(1-\rho^2)/(2\zeta^3)\).
[Optimized circular loss and its wider radial weight](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac8-optimized-monotone-angular-remainder)

Write the projected profile as \(z=A\phi v+r\), with
\(|v|=1\), \(\|r\|_W\le Ah\), and \(A\le A_*\).
On an interval \(I\) in the interior polynomial row, let
\(F\ge\sup_I|\phi|\) and \(R\ge\sup_I dm/(W\,dn)\).
Let \(G\subset I\) be the actual radii at which all three masses
lie in the cube. If \(\epsilon>A_*F\), every bad radius in \(I\)
has \(|r|\ge\epsilon-A_*F\). Hence its tilted mass is at most
\[
 b= \frac{R A_*^2 h^2}{(\epsilon-A_*F)^2}.
\]
Write \(V_I=\int_I|\phi-\mathbb E_{m|I}\phi|^2\,dm\)
for unnormalized variance. Use zero penalty if \(m(I)\le b\).
Otherwise adding the missing set to the variance objective at
the mean on \(G\) shows
\(V_G(\phi)\ge V_I-4F^2b\). Projection off constants on \(G\)
and the triangle inequality yield
\[
 V_G(z)^{1/2}\ge
 A\bigl(\sqrt{[V_I-4F^2b]_+}-\sqrt R h\bigr)_+.
\]
Use only the pairs in \(G\times G\) for the separable angular
loss. It is at least \(2C_K(1/10)m(G)V_G(z)\).
Since \(\|z\|_W^2\le A^2(1+h^2)\), this gives a lower
coefficient relative to the row norm,
\[
 \vartheta=
 \frac{C_K}{5(1+h^2)}
       [m(I)-b]_+
       \bigl(\sqrt{[V_I-4F^2b]_+}-\sqrt R h\bigr)_+^2 .
\]
This loss concerns the difference between actual angular
pairings and independently aligned arcs. The Taylor reserves
in the full-row comparison concern the remaining aligned-arc
energy. In the scaled radial bootstrap \(d\nu=(1-\rho^2)\,dn\),
so the angular gain in the normalized spectral comparison is
\(\vartheta/(1-\rho^2)\). The checker uses the smaller
\(\vartheta\), which still subtracts a valid reserve.

The checker evaluates the variance and \(F\) on
\(I=[1/4,3]\) by directed interval integration. In scaled
coordinates the density ratio is
\(4\zeta^{3/2}e^{-(\zeta-1)y^2}/(\Gamma(3/2)P_{\rm row}(y))\),
where the row polynomial has nonnegative coefficients. It
can be bounded by its value at the left endpoint.
In a directed late-stage diagnostic at \(0.710\), with
\(A_*\le0.008188\) and \(h\le0.043597\), the optimized
angular term pays more than \(0.0347\) times the row norm
squared. The diagnostic uses the stage row with first gain
\(1.8129\) and gains \(0.3919,0.2102,0.1097,0.0565\) for
orders \(3,5,7,9\), respectively. With the same interval and
the first-mode-only kernel \(K_0=4\), the directed lower
certificate is \(0.01182\). The stronger tilt nearly triples
this specific reserve.

The same checker certifies the interval
\([70999/100000,71/100]\). It activates the degree-two gain
at the 71st update and gives a terminal norm below \(1.995035\).
The receipt includes both the slab and the separate endpoint run.
Other rates between this slab and the continuous lower interval
require separate certificates.


Starting from the original first-tilt seed and zero higher
tilt gains, the angular terminal checker certifies the strict
comparison at \(0.710\) after 65 gain updates. Its normalized
upper bound is \(1.969627\), and the terminal angular loss
coefficient used is greater than \(0.032718\). The same
comparison holds throughout \([0.70999,0.710]\) after 72
updates, with normalized upper bound \(1.990182\) and angular
coefficient greater than \(0.0126337\).
These runs use the compensated odd Taylor reserves and the
optimized angular loss. They supply a second comparison on the
band covered by the degree-two phase route. A matched calculation on the terminal
band row changes only \(K_0\) to \(4\) and recomputes the radial
tilt and the associated missing-mass penalty. This first-mode-only
reserve is about \(0.00007386\), giving a comparison bound above
\(2.0027\) on the same row. The wider angular weight makes the
terminal test strict with the retained stage bounds.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_full_row_angular_reserve.py --verify --workers 2
~~~

[Angular terminal checker](check_three_cell_full_row_angular_reserve.py)
· [Directed receipt](three_cell_full_row_angular_reserve_verification.json.xz)
