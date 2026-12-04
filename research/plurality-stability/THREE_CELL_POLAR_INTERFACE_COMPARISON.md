# Exact energy comparison in the polar interface chart

On \([.90,.91]\) the [global polar chart](THREE_CELL_GLOBAL_POLAR_CHART.md)
represents nearby maximizers by one switch for each pair on every
circle of radius at least \(1/125\). Use a central disk of
radius \(\delta=\sqrt{1-r^2}/50\), which lies between \(1/125\)
and \(9/1000\) on this band. Keep the actual assignment on the
central disk and retain its two mass constraints. The two
directed radial spectral bounds below then imply strict
simplex comparison for every nonsimplex maximizer in the
chart. In particular every balanced planar global maximizer
within Gaussian label mismatch \(3/200000\) of a centered
simplex is a simplex on the full band \([.90,.91]\).

## Balanced interpolation and exact angular Hessian

Use \(R,S\) for physical radii, \(r\) for the correlation,
\(d=1-r^2\), and \(\kappa=rRS/d\). Let \(I=[\delta,\infty)\),
\(d\mu(R)=R e^{-R^2/2}\,dR\) and
\(d\nu(R)=(R/d)e^{-R^2/(2d)}\,dR\).
On \(I\) interpolate each angle of \(A\) linearly from the
corresponding reference angle of \(T\). Write \(2\pi w_e(R)\)
for the signed angular displacement and use \(v_e=e_j-e_i\)
for the jump that adds label \(j\) and removes label \(i\) as
this angle increases. The cyclic jumps satisfy
\(v_e\cdot v_f=3\,1_{\{e=f\}}-1\).
In \(B_\delta\) interpolate the label vector linearly from
\(1_T\) to \(1_A\), giving a fractional assignment there.
The exterior order of the angles is preserved by interpolation.
Both the interior and exterior masses are affine, so the full
competitor is exactly balanced for every interpolation parameter.
Only its endpoints matter for the comparison.

Rotate \(T\) by the mean of the three exterior angular
displacements, with radial measure \(\mu|_I\) normalized.
The magnitude of this rotation is at most
\(2\pi(3/200000)/(3\mu(I))<1/30000\), since the former exterior
transfers are disjoint angular intervals and have total mass
at most \(3/200000\). The new shifts have
\(\sum_e \int_I w_e\,d\mu=0\). This rotation leaves all
angular displacement differences unchanged.
The compact depth and exterior cone estimates give
\(\lvert 2\pi w_e\rvert\le\pi/12+1/30000\).
Before the common rotation they give \(\lvert 2\pi w_e\rvert
\le\pi/12\), so any difference of two displacement angles has
magnitude at most \(\pi/6\).

Set
\[
 K_0(R,S)=\frac{RS}{d}\exp\left(-\frac{R^2+S^2}{2d}\right).
\]
The exterior–exterior term has second derivative
\[
 -\iint_{I^2} K_0(R,S)
 \sum_{e,f} (v_e\cdot v_f)
     e^{\kappa\cos(\alpha_e^\tau(R)-\alpha_f^\tau(S))}
                   (w_e(R)-w_f(S))^2\,dR\,dS .            \tag{PH1}
\]
Here \(\alpha_e^\tau\) denotes the interpolated angle of ray \(e\).
For a label arc \([a,b]\) and its matching arc \([c,d_0]\) at
the other radius, take any twice antiderivative of
\(t\mapsto e^{\kappa\cos t}\). The integral over the angle
rectangle equals its values at \(b-c,a-d_0\) minus its
values at \(a-c,b-d_0\). Differentiating twice along the affine
endpoint paths gives the displayed signs. Summing over labels
identifies the coefficient at each pair of endpoints with the
negative Gram matrix of cyclic jumps. The angular normalization
\((2\pi)^{-2}\) cancels the squares of the angle normalization
in \(w\). The integrals are dominated by a constant times
\(K_0 e^\kappa\), which is integrable for \(r<1\).

Integrate (PH1) against \(1-\tau\) over \(0\le\tau\le1\).
The same-ray kernel is bounded below by \(A\), the different-ray
kernel above by \(B\), where
\[
 \begin{split}
 A(R,S)&=K_0 e^\kappa\int_0^1(1-\tau)
                    e^{-\kappa\tau^2(\pi/6)^2/2}\,d\tau,\\
 B(R,S)&=K_0\int_0^1(1-\tau)
                    e^{\kappa\cos(2\pi/3-\tau\pi/6)}\,d\tau .
 \end{split}                                               \tag{PH2}
\]
The inequalities follow from \(\cos t\ge1-t^2/2\) and
the separation of different reference rays. In the first line
the full exponential \(e^\kappa\) is retained, with a factor
bounded below by a constant times \((1+\sqrt\kappa)^{-1}\).

Write \(D(R)=\int_I(A-B)(R,S)\,dS>0\). Regard \(D\) as a
multiplication operator and the symmetric kernels as integral
operators with Lebesgue measure. Decompose the three edge
coordinates orthogonally into the common displacement direction
and the two centered directions. For a common radial coordinate
\(u\), the upper bound in (PH1) integrates to
\(-4\langle u,(D-(A-B))u\rangle\). For each centered
coordinate \(u\) it integrates to
\(-4\langle u,(D-(A+B/2))u\rangle\). Indeed the sum of the
different-edge squares for a unit centered label vector equals
\(2(u(R)^2+u(S)^2+u(R)u(S))\). In the common direction it
equals \(2(u(R)-u(S))^2\). The common coordinate has zero
ordinary \(\mu\)-mean by the chosen rotation.

## The exact center mass term

Let \(q=(1_A-1_T)1_{B_\delta}\) and
\(m=\gamma_2((A\ne T)\cap B_\delta)\) in the new gauge.
Set \(a_e=\int_I w_e\,d\mu\) and \(b_e=\int_I w_e\,d\nu\).
Balance gives \(\int q\,d\gamma_2=-\sum_e v_e a_e\).
Consequently
\(\|\int q\|^2=3\|a\|^2\le2m^2\).

Let \(L_{\rm in}=-\langle q,T_r1_T\rangle\). On the small disk
every reference pair contrast has normal derivative at least
\(1.19\), along its positive normal. At the origin this
derivative is \(3r/(2\sqrt{2\pi}\sqrt d)\).
The Hessian norm of the contrast is at most \(r^2/d\),
as follows from \(\mathbb E|Z^2-1|=4\phi(1)<1\).
Each contrast vanishes on its full supporting line.
The Gaussian measure of points in \(B_\delta\) of depth
between zero and \(h\) into any one side of such a line is
at most \(\delta h/\pi\). For all six ordered label transfers
the distribution of their depths therefore has cumulative
mass bounded by \(6\delta h/\pi\). Layer cake gives
\[
       2 L_{\rm in}\ \ge\
            \frac{1.19\pi}{6\delta}m^2\ >69m^2.            \tag{PH3}
\]

The first derivative of the full stability at the reference
is \(-2L_{\rm in}\), since the exterior boundary speeds
transfer between exactly tied reference scores. In the
interior-reference against exterior term, the second derivative
is nonpositive. Indeed for any observation angle within
\(\pi/6\) of a reference pair ray, the corresponding pair
contrast of \(T1_{B_\delta}\) has strictly positive angular
derivative toward the advanced label. The reflection through
the observation angle orders the underlying sector contrast in
that direction, on each source circle, and folding its Gaussian
derivative gives the sign. Increasing the wall angle removes
the advanced label, so this derivative gives nonpositive
quadratic terms. The full interpolation remains in the
stated angle range.

The remaining contributions to the stability change are
\(\langle q,T_r q\rangle\) and
\(2\langle q,T_r(1_A-1_T)1_{\{|x|\in I\}}\rangle\).
In the first term replace the relative Mehler kernel by its
value \(1/d\) at the origin. On \(B_\delta^2\), the absolute
error is bounded by
\[
 \frac{\exp((r+r^2)\delta^2/d)-1}{d}.
\]
Thus the first term is at most \(3\|a\|^2/d+.010m^2\).
In the second term freeze just its central argument at zero.
Integration of the exterior label changes against this kernel
gives \(\sum_e v_e b_e\), using \(d\nu\) above. The resulting
term is exactly \(-6 a\cdot b\). This sign keeps the
interior and exterior mass corrections coupled.

For the remaining mixed error put
\[
 H(R)=e^{r\delta R/d}-1+\frac{r^2\delta^2}{2d}.
\]
For \(x\in B_\delta\) and \(|y|=R\), the relative difference
between \(M_r(x,y)\) and \(M_r(0,y)\) in absolute value is
at most \(H(R)\), by separating the centered quadratic
factor from the linear exponential factor. The mixed error
has absolute value at most \(4mX\), where
\[
 X=\int_I H(R)\sum_e |w_e(R)|\,d\nu(R).
\]
Here both label differences have Euclidean norm at most
\(\sqrt2\), and at each exterior radius the three transfer
intervals are disjoint. With the measure normalization above,
\[
 4mX\le5m^2+\tfrac45 X^2,\qquad
 X^2\le3\|h\|_2^2\sum_e\|D^{1/2}w_e\|_2^2,\qquad
 h=(H\,d\nu/dR)/\sqrt D.                                   \tag{PH4}
\]

## Sufficient radial operator bounds

Define the two radial probes
\(\mathfrak a=(d\mu/dR)/\sqrt D\) and
\(\mathfrak b=(d\nu/dR)/\sqrt D\).
In the following displays \(u\otimes v\) sends \(w\) to
\(u\langle v,w\rangle\).
Let \(P\) be the orthogonal projection away from
\(\mathfrak a\). Define the self-adjoint operators
\[
 \begin{split}
 \mathcal K_{\rm common}
   &=P D^{-1/2}(A-B)D^{-1/2}P,\\
 \mathcal K_{\rm centered}
   &=D^{-1/2}(A+B/2)D^{-1/2}
     +\frac{3/d-(3/2)\,63.98}{4}\,
                      \mathfrak a\otimes\mathfrak a\\
   &\hspace{12mm}
     -\tfrac34(\mathfrak a\otimes\mathfrak b+
                        \mathfrak b\otimes\mathfrak a).
 \end{split}
\]
A sufficient strict comparison is
\[
   \max\{\lambda_{\max}(\mathcal K_{\rm common}),
                  \lambda_{\max}(\mathcal K_{\rm centered})\}
                     +\tfrac35\|h\|_2^2<1.                \tag{PH5}
\]
Indeed (PH3)–(PH4) spend at most \(5.010m^2\) on the errors.
Of the remaining \(63.990m^2\), use \(63.98m^2\) to control
the centered ordinary radial mean, with \(m^2\ge3\|a\|^2/2\).
This gives the centered operator and leaves a strict reserve
if \(m>0\). The sign of the rank-two term is fixed by the
exact balance identity. A positive margin in (PH5) bounds
the difference of the endpoint stabilities by a strictly
negative multiple of \(\sum_e\|D^{1/2}w_e\|_2^2\) and
the remaining nonzero interior mismatch. Thus a verification
of (PH5) over the band gives rigidity throughout the
\(3/200000\) winner chart, in the plane.

## Directed verification of the full angular comparison

The full operator test holds on \(9/10\le r\le91/100\) with
upper bound \(0.986\). Use the physical joining radius
\(\delta=\sqrt{1-r^2}/50\in[.008,.009]\). The compact and
global polar charts apply throughout the exterior. The wide phase
cones give an angle bound \(\pi/12\) before the common rotation.
Consequently the displacement differences needed in (PH2) are
bounded by \(\pi/6\). The assignment inside \(B_\delta\) is
unrestricted apart from the imposed balance.

Use the same comparison (PH1)–(PH5) with this joining radius.
The reference origin gradient and Hessian estimates in (PH3)
give normal derivative greater than \(1.19\) throughout
\(B_{.009}\). The verification uses
\[
  \frac{3(.90)}{2\sqrt{2\pi}\sqrt{.19}}
        -\frac{.91^2}{1-.91^2}(.009)>1.19 .
\]
Thus the depth layer estimate gives \(2L_{\rm in}\ge69m^2\).
The central kernel remainder is less than \(.010m^2\), using
\[
   \frac{2}{1-.91^2}
       \left[\exp\!\left(\frac{(.91+.91^2)(.009)^2}{1-.91^2}\right)-1\right]<.010.
\]
Use the \(.009\) upper bound for \(\delta\) in \(H\).
After the \(5m^2\) mixed-error charge, at least \(63.99m^2\)
remains. Use \(63.98m^2\) in (PH5), leaving strict reserve.

### Fixed radial comparison throughout the band

Write the standardized radius as \(x=R/\sqrt d\), where
\(d=1-r^2\). The exterior starts at \(x=1/50\) and has
\[
 d\nu=x e^{-x^2/2}\,dx,\qquad d\mu_r=d\,x e^{-d x^2/2}\,dx .
\]
The two radial kernels of (PH2) are \(d\) times angular
factors relative to \(\nu\otimes\nu\). Put \(r_0=.90\),
\(\Delta=.524\), \(c=.523\), and define fixed angular factors
\[
 \begin{split}
 \mathcal A(k)&=e^k\int_0^1(1-t)e^{-k\Delta^2t^2/2}\,dt,\\
 \mathcal B(k)&=\int_0^1(1-t)e^{k\min(0,-1/2+ct)}\,dt,\qquad
 k=r_0xy .
 \end{split}
\]
They bound the two angular factors from below and above,
respectively. The first is increasing in \(k\), and the second
is decreasing in \(k\), allowing the common evaluation at \(r_0\).
For \(0\le v\le\pi/6\),
\(\cos(2\pi/3-v)\le0\) and
\(\cos(2\pi/3-v)\le-1/2+(\sqrt3/2)v+v^2/4\).
The chosen rational \(\Delta,c\) enclose these inequalities
on the entire interpolation \(v=t\pi/6\). Also
\(\mathcal A(k)\ge1/2\ge\mathcal B(k)\).

Partition \([1/50,70]\) into the \(1071\) panels of the
checker. On a panel product replace the lower and upper
kernels by \(\mathcal A(r_0l_i l_j)\) and
\(\mathcal B(r_0l_i l_j)\), respectively, where \(l_i,l_j\)
are the lower panel endpoints. Both enclosures follow from
monotonicity. On products with an exterior argument
\(x>70\), keep the continuous fixed angular bounds.
For \(x\in I_i\subset[1/50,70]\), use the row lower bound
\[
   D_i=\sum_j \nu(I_j)\left(\mathcal A(r_0l_il_j)
                                  -\mathcal B(r_0l_il_j)\right)>0 .
\]
This drops the nonnegative contribution from \(y>70\).
For \(x>70\), use the full row \(D_\infty(x)\).
With this notation the reduced diagonal measure is
\(d D_i\,d\nu\) or \(dD_\infty(x)\,d\nu\), respectively.
All the two-column energy comparisons and the Cauchy–Schwarz
bound in (PH4) remain valid with these row lower bounds.

### Finite block and probe bounds

With respect to the panel-constant orthonormal basis in
\(L^2(\nu)\), the two normalized matrices have entries
\[
  (A_{\rm fin})_{ij}
   =\mathcal A(r_0l_il_j)\frac{\sqrt{\nu(I_i)\nu(I_j)}}{\sqrt{D_iD_j}},
 \qquad
  (B_{\rm fin})_{ij}
   =\mathcal B(r_0l_il_j)\frac{\sqrt{\nu(I_i)\nu(I_j)}}{\sqrt{D_iD_j}}.
\]
The matrices vanish on the orthogonal complement of
panel-constant functions. The projection of the two probes is
\[
   a_i=\frac{\mu_r(I_i)}{\sqrt{dD_i\nu(I_i)}},\qquad
   b_i=\sqrt{\frac{\nu(I_i)}{dD_i}}.
\]
The probe \(b\) lies in the constant subspace. The other
probe has one further component of norm \(t\), perpendicular
to that subspace. On a panel \(d\mu_r/d\nu=d\,e^{r^2x^2/2}\).
Bounding its variance under normalized restriction of \(\nu\)
by one quarter of its squared range gives
\[
 t^2\le
 \sum_i \frac{\nu(I_i)}{4dD_i}
      \left[d e^{r^2h_i^2/2}-d e^{r^2l_i^2/2}\right]^2 ,
\]
where \(h_i\) is the upper endpoint. Append this single
perpendicular coordinate. The coefficient of \(a\otimes a\)
in the centered test is negative. In that last coordinate
drop its negative diagonal term, leaving a matrix affine
in \(t\); it suffices to check \(t=0\) and the displayed
upper bound for \(t\). In the common test subtract
\(2a\otimes a\) on the full radial space before restriction
to the zero-mean subspace. Its quadratic form equals the
original on that subspace. The same affine last-coordinate
upper bound applies.

The checker evaluates the kernel blocks at the frozen rate
once. It evaluates the exact ordinary mass and residual probes
on all 100 adjacent rate slabs of width \(1/10000\).
For the first probe's variation, the derivative of
\((d\mu_r/d\nu)/\sqrt d\) is this density times
\(r(x^2-1/d)\). For the second probe the logarithmic
derivative is \(r/d\). Together with the exact panel masses
these identities bound the Euclidean changes in the two
finite probe vectors. For a changing probe with norm error
\(\epsilon\), the rank-one change is bounded by
\(\epsilon(2\|a\|+\epsilon)\). The mixed rank-two change
is bounded by the triangle inequality applied to each
factor. Use the maximum of the centered rank coefficient
on the rate slab. The \(H\)-probe square is bounded by
the sum of \(b_i^2\) times the panel supremum of \(H^2\).
Its upper bound on the finite block is \(.0014\).

All scalar special functions and integral formulas have
Arb enclosures. For the finite matrix, the code checks each
converted midpoint against its two neighboring IEEE binary64
values. The powers used in the scaled Gaussian row retain
ordinary products for potentially zero-crossing Arb inputs.
The exponentials in \(A_{\rm fin},B_{\rm fin}\) and \(D_i\)
are rescaled by \(e^{-r_0^2 l_i^2/2}\) before binary64
conversion. All assembly errors are bounded in operator
norm by \(10^{-9}\). For this bound, the normalized kernel
entries are at most three in magnitude, the midpoint probe
norms are at most one and three, the appended value is below
\(.03\), and the rank coefficient has magnitude below \(25\).
The products forming each entry use fewer than \(16\)
binary64 operations with intermediates bounded by \(100\)
after scale normalization. Including the enclosed conversions,
the total assembly error is below \(10^{-9}\) after summing
over a row.

For each matrix, a floating factorization only proposes a
binary64 triangular \(L\) at a chosen level \(\lambda\).
The checker independently majorizes the symmetric matrix
by using \(LL^\mathsf T\succeq0\) exactly and bounding the
residual of the product with the usual IEEE dot-product
error. Every entry of \(L\) has magnitude less than three.
A length-\(n\) dot error is at most
\(9n\gamma_n\), where
\(\gamma_n=n\,2^{-52}/(1-n\,2^{-52})\).
The two subtractions and any underflow are covered by the
remaining slack in \(100n^3 2^{-52}\) after summing each
row's residual errors. The test only uses the proposed
binary64 entries of \(L\), without an accuracy assumption
on the Cholesky solver. The verified finite upper value
is below \(.985\) for both tests throughout the band,
including the enclosing mass-probe perturbations.

### Infinite radial tail

For the finite row the replay proves
\[
    e^{-(r_0h_i)^2/2}D_i \ge \tfrac1{2000}\min(l_i,1).
\]
Since \(l_i\ge(2/5)h_i\), this gives
\(D_i\ge e^{(r_0x)^2/2}\min(x,1)/5000\) for each point
of the panel. For \(x\ge70\), restrict the continuous row
integral to \(y\in[r_0x-1,r_0x+1]\). Writing
\(F(g)=\int_0^1(1-t)e^{-g t^2}\,dt\), the difference
after factoring off \(e^k\) is at least
\(F(g)(1-e^{-4k/5})\), where \(g=k\Delta^2/2\).
The elementary cutoff \(t\le1/(2(1+\sqrt g))\)
gives \(F(g)\ge9/(32(1+\sqrt g))\).
On the retained source interval,
\(\sqrt g\le .36x\), \(1-e^{-4k/5}\ge.99\),
and the integral of \(y e^{-(y-r_0x)^2/2}\) is at
least \((3/2)x\). Thus
\(D_\infty(x)\ge e^{(r_0x)^2/2}/2\).

Since \(\mathcal A(k)+\mathcal B(k)/2\le(3/4)e^k\),
the squared kernel bound for either normalized operator on
\(x\ge70\) is
\[
 \frac{(3/4)^2}{(1/5000)(1/2)}(1+x)(1+y)
 \exp[-.0099x^2-.9(y-m_x)^2],\qquad
 m_x=\frac{2r_0x}{1+r_0^2}\le x.
\]
The exponent follows by completing the square in the
normalized joint Gaussian. Integrating in \(y\) gives
at most \(4(1+x)\) times the other factors. The integral of
\((1+x)^2e^{-.0099x^2}\) on \(x\ge70\) is bounded by
\[
 (1+1/70)^2
 \left(\frac{70}{2c}+\frac1{4c^2\,70}\right)e^{-c70^2},
 \qquad c=.0099.
\]
Including the symmetric range \(y\ge70\), the resulting
Hilbert–Schmidt norm is less than \(10^{-6}\).
The same row lower bound gives tail norms below \(10^{-30}\)
for \(a,b,H\). For example \(a^2\) is bounded by
\(.38 x e^{-.076x^2}\) in Lebesgue measure, \(b^2\) by
\(12x e^{-.9x^2}\), and the \(H\)-weighted \(b^2\) by
\(48 x e^{-.89x^2}\). The rank corrections from these
tail probes are therefore less than another \(10^{-6}\).
The two operators and the additive correction in (PH5)
have upper sum below
\[
    .985+2\cdot10^{-6}+\tfrac35(.0015)<.986 .
\]

[Directed radial operator replay](check_three_cell_polar_interface_comparison.py)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_polar_interface_comparison.py band
~~~
