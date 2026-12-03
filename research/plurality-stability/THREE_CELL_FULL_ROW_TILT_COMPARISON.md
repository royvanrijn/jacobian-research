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

The odd powers of the negative remainder (SR2) have
nonnegative coefficients. For odd \(j\ge3\), the integrated
coefficient in units \(C=\rho d/(2\pi)\) is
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
