# Low-rank radial compression and joint angular prices

Fix \(197/250\le r\le4/5\). For any measurable balanced circular
width profile \(p:[0,\infty)\to\Delta_3\), write \(b=(1,1,1)/3\),
\(z=p-b\), \(d\nu(t)=e^{-t}dt\) and \(w(t)=\min(\sqrt t,1)\).
Let \(d_*\) denote the lower diagonal row in (RS2), extending the
notation to \(d_*=(6/25)\sqrt t\) on \(t<19/100\).
The positive radial energy in the exact aligned-arc gain satisfies
the following two estimates.
\[
 Q_r:=\sum_{j\ge1}r^{2j}\left|\int L_jz\,d\nu\right|^2
 \le \frac{153}{200}\int d_*|z|^2\,d\nu+
             \frac{6781}{10000}|\beta_1|^2,                       \tag{RP1}
\]
and
\[
 Q_r\le \frac{467}{1000}\int d_*|z|^2\,d\nu+
             \frac{503}{625}|\beta_1|^2+\frac{3943}{10000}|\beta_2|^2.
                                                                    \tag{RP2}
\]
Here \(\mathbf L(t)=((4/5)^j L_j(t))_{j=1}^{16}\) is fixed across
the band and \(\beta_j=\int (y_j^{\mathsf T}\mathbf L)z\,d\nu\).
The dyadic directions \(y_1,y_2\) are the arrays in the checker
divided by \(2^{24}\). Each \(\beta_j\) belongs to the two-dimensional
centered label plane. The estimates leave the full nonnegative
angular variance in the comparison. The signed support bound below
can enforce that the radial and angular terms use the same widths.
[Lower diagonal row (RS2)](THREE_CELL_RADIAL_SUPPORT_PRESSURE.md#diagonal-loss-and-its-directed-lower-row)
· [Directed checker](check_three_cell_radial_angular_prices.py)

## Directed radial reduction

Use the row measure \(d_*\nu\). The functions representing the
components of \(\int\mathbf L z\,d\nu\) on the subspace
\(\int z\,d\nu=0\) are \((\mathbf L-\bar{\mathbf L})/d_*\), where
\[
 \bar{\mathbf L}=\frac{\int\mathbf L/d_*\,d\nu}{\int 1/d_*\,d\nu},
 \qquad
 G=\int\frac{(\mathbf L-\bar{\mathbf L})(\mathbf L-\bar{\mathbf L})^{\mathsf T}}
                   {d_*}\,d\nu .
\]
This follows by subtracting the projection onto \(1/d_*\), the
function representing the balance constraint. The integrals are
finite at the origin since \(d_*\) there is proportional to \(\sqrt t\).

For proposed rational coefficients \(\tau_j>0\) set
\(P=I-\sum_j\tau_j y_j y_j^{\mathsf T}\).
If \(P\succ0\) and \(G\preceq kP^{-1}\), then
\[
 \left|\int\mathbf L z\,d\nu\right|^2-\sum_j\tau_j|\beta_j|^2
 =\sum_i\left|P^{1/2}\int\mathbf L z_i\,d\nu\right|^2
 \le k\int d_*|z|^2\,d\nu.
\]
Indeed \(P^{1/2}GP^{1/2}\preceq kI\) bounds the squared norm of the
operator with the centered probes. For the finite radial head,
using \(4/5\) in place of \(r\) increases each positive squared term.
For the tail, (DV5) adds at most
\(\epsilon_{16}(4/5)(25/6)\int d_*|z|^2\,d\nu\), since \(w/d_*\le25/6\).
The checker integrates the entries of \(G\) by Gaussian moments
in \(u=\sqrt t\) and uses directed symmetric elimination on \(P\)
and \(kP^{-1}-G\). For (RP1), \(k=757/1000\) and the minimum
pivots exceed \(0.6737\) and \(0.00647\). For (RP2), \(k=459/1000\)
and they exceed \(0.4088\) and \(0.00626\). The tail coefficient is
less than \(0.007982\).
[Origin-sensitive radial tail (DV5)](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md#finite-priced-comparison-with-an-origin-sensitive-remainder)

Write either bound as \(Q_r\le c\int d_*|z|^2+\sum_j\tau_j|\beta_j|^2\).
By (RS1), a profile with nonnegative exact aligned-arc gain must
then satisfy
\[
  \int w|z|^2\,d\nu
  \le \frac{\sum_j\tau_j|\beta_j|^2}{(1-c)(6/25)}.                 \tag{RP3}
\]
This uses \(\mathscr D_r\ge d_*|z|^2\), where
\(\mathscr D_r=|z|^2-g_x(p)\) is the local angular diagonal loss,
together with the nonnegative angular variances. The weighted
consequence of (AB3) excludes nonconstant profiles with
\(\int w|z|^2\,d\nu\le2\cdot10^{-6}\). Thus (RP1) and (RP3)
exclude \(|\beta_1|\le1/2500\) for any nonconstant profile with
nonnegative gain. The rank-two version excludes the corresponding
ellipsoid \(\sum_j\tau_j|\beta_j|^2\le
(1-c)(6/25)2\cdot10^{-6}\).
[Weighted consequence of (AB3)](THREE_CELL_ADAPTIVE_DV6_MOMENT_BALL.md#consequence-for-weighted-profile-distance)

## Exact one-probe moment domain

For (RP1) let \(\varphi=y_1^{\mathsf T}\mathbf L\). Let \(L\) and
\(U\) be the integrals of \(\varphi\) over its bottom and top
\(\nu\)-terciles, respectively. Then the exact feasible domain of
\(\beta_1\) is
\[
  \left\{\beta\in[L,U]^3:\ \sum_i\beta_i=0\right\}.                 \tag{RP6}
\]
The bounds on each coordinate follow by the scalar threshold
rearrangement with \(0\le p_i\le1\) and \(\int p_i\,d\nu=1/3\).
The three quantile blocks yield the vector \((L,-L-U,U)\), since
\(\int\varphi\,d\nu=0\). The middle integral lies between the two
extremes. The vertices of (RP6) are the permutations of this
vector: the intersections of two upper faces or two lower faces
are infeasible except in the degenerate cases, since the middle
integral lies in \([L,U]\). All vertex vectors are attainable by
permuting the quantile assignment, and their convex combinations
are feasible width profiles. As the gain is invariant under
label permutations, the ordered sector of this polygon suffices.
For any chosen real \(u_0,\ell_0\),
\[
  U\le u_0/3+\int(\varphi-u_0)_+\,d\nu,\qquad
  L\ge \ell_0/3-\int(\ell_0-\varphi)_+\,d\nu .
\]
These estimates give a directed enclosing polygon without needing
exact quantile roots. With thresholds \(u_0=343/1000\) and
\(\ell_0=-448/1000\), the checker proves \(U<27147/100000\) and
\(L>-12423/50000\). It integrates the signed polynomial on panels
where its sign is certified, bounds the positive part on the
remaining panels, and uses the Laguerre bound on \(t>40\).
With several probes the joint domain is
generally smaller than the product of the scalar domains.

## Angular variance prices with shared widths

For \(m\ge1\) write \(h_{mi}(t)=\sin(m\pi p_i(t))\).
Use \(d=1-r^2\), the normalized Gamma measures
\(\mu_n=\Gamma(1+n/2,d)\) with shape and scale as displayed, and set
\(w_n=d\mu_n/d\nu\). For \(n\ge m\) of the same parity as \(m\), let
\[
  b_n=d(2r)^n\Gamma(1+n/2)^2/n!,\qquad
  q^\oplus_{n,m}=2^{1-n}\binom n{(n-m)/2},\qquad
  a_{nm}=\frac{b_n q^\oplus_{n,m}}{(m\pi)^2}.
\]
Write \(n\sim m\) for this indexing rule. In (RS1), the part of the
subtracted variance with frequency \(m\) and degree \(n\le N\) is
\(\sum_i\mathcal E_{m,N}(h_{mi})\), where
\[
 A_{m,N}h(t)=\sum_{\substack{n\le N\\n\sim m}}
             a_{nm}w_n(t)\big(h(t)-\mathbb E_{\mu_n} h\big),
 \qquad
 \mathcal E_{m,N}(h)=\langle h,A_{m,N}h\rangle_\nu .
\]
This is the Dirichlet form of the nonnegative symmetric kernel
\(\sum_{n\le N,\ n\sim m}a_{nm}w_n(t)w_n(t')\) relative to \(\nu\).
Every omitted variance is nonnegative. For any fixed bounded
probes \(\psi_{ma}\), write \(g_{ma}=A_{m,N}\psi_{ma}\) and
\[
 G^{(m)}_{ac}=\langle\psi_{ma},A_{m,N}\psi_{mc}\rangle_\nu
   =\sum_{\substack{n\le N\\n\sim m}}a_{nm}
         \operatorname{Cov}_{\mu_n}(\psi_{ma},\psi_{mc}).
\]
Testing \(\mathcal E_{m,N}\big(h-\sum_a\lambda_a\psi_{ma}\big)\ge0\)
gives the exact inequality
\[
  \mathcal E_{m,N}(h)\ge
  2\sum_a\lambda_a\int g_{ma}h\,d\nu
                   -\lambda^{\mathsf T}G^{(m)}\lambda.             \tag{RP4}
\]
Step probes need only incomplete Gamma integrals. For example, for
\(\psi_{ma}=1_{[0,T_a]}\), the covariance is
\(\mu_n([0,\min(T_a,T_c)])-\mu_n([0,T_a])\mu_n([0,T_c])\).
There is no need to invert or whiten \(G^{(m)}\).

Fix candidate radial moments \(\widehat\beta_j\) and let \(s_r=\int f_r(t,p)\,d\nu\)
be the common angular feature from (CM5). On profiles with
\(\beta_j=\widehat\beta_j\), \(s_r\le S\), and ordinary balance,
choose label-vector prices \(\eta_j,\xi\), \(\zeta\ge0\), and arbitrary
angular prices \(\lambda_{mi}\) for each frequency and each of the
three labels. Then (RS1), (RP1) or (RP2), and (RP4) give
\[
\begin{aligned}
 X_r(p)\le {}&
 \sum_j\big(\tau_j|\widehat\beta_j|^2+\eta_j\cdot\widehat\beta_j\big)
 +\zeta S+\sum_{mi}\lambda_{mi}^{\mathsf T}G^{(m)}\lambda_{mi}\\
 &+\int\max_{q\in\Delta_3}
 \bigg[
   -\mathscr D_r(t,q)+c\,d_*|q-b|^2-\xi\cdot(q-b)
   -\sum_j(y_j^{\mathsf T}\mathbf L(t))\,\eta_j\cdot(q-b)\\
 &\hspace{35mm}
   -\zeta f_r(t,q)
   -2\sum_{m,i,a}\lambda_{mi,a}g_{ma}(t)\sin(m\pi q_i)
 \bigg]\,d\nu(t).                                                  \tag{RP5}
\end{aligned}
\]
The term \(\zeta f_r\) can be omitted by taking \(\zeta=0\).
The sign of this price is justified by \(\zeta(S-s_r)\ge0\).
For a nonnegative-gain candidate, \(S=377/1000\) is valid on the
stated band by (AS5). All local terms in the support use the same
\(q\). In particular the sine terms need independent prices for
the three labels, since their sum is not constrained to vanish.
With prices fixed, the right side is convex in
\((\widehat\beta_j)_j\). To certify it strictly negative over a
moment polytope, it suffices to check its vertices. In the rank-one
case each fixed price gives a disk in the centered label plane,
by completing the square in the terms involving \(\widehat\beta_1\).
The outer cover (RP8) and relative comparison (RP9) use this
framework to exhaust the admissible moment domain.
[Common angular response (CM5)](THREE_CELL_COMMON_MOMENT_SLICES.md)
· [Band bound on the common response (AS5)](THREE_CELL_COMMON_MOMENT_ANGULAR_SCHUR.md#a-scalar-price-accounts-for-the-radial-head)

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_prices.py

## Directed replay of a joint price cell

Define orthonormal label coordinates
\(\beta_x=(2,-1,-1)\cdot\beta_1/\sqrt6\) and
\(\beta_y=(0,1,-1)\cdot\beta_1/\sqrt2\).
A single dyadic price witness in (RP5) gives
\[
 X_r(p)<-1/2000
 \quad\text{if}\quad
 197/250\le r\le4/5,\quad
 |\beta_x-1/4|\le1/500,\quad |\beta_y-1/25|\le1/500.              \tag{RP7}
\]
This test uses no bound on the common-axis moment. The prices and
all step functions are fixed over the band. The verifier splits the
band into four slabs of length \(3/1000\) to enclose coefficients.

For each of the nine angular channels and each of the three labels,
combine the probes into one step function
\(\Psi_{mi}=\sum_a\lambda_{mi,a}\psi_{ma}\) and use polar degrees
\(n\le60\) in (RP4). The survival coordinates of the step boundaries
are rational. For \(0<a<b<\infty\), the \(\Gamma(s,d)\) mass of
\([a,b]\), as a function of its scale \(d\), has derivative with the
sign of \(a^s e^{-a/d}-b^s e^{-b/d}\). It has a unique maximum at
\((b-a)/(s\log(b/a))\). The first and last strips are monotone in
\(d\). Use these facts and directed incomplete Gamma integrals
to bound the strip masses and means. For the upper variance
enclosure one may use
\(\operatorname{Var}_{\mu_n}(\Psi_{mi})\le
\mathbb E_{\mu_n}[(\Psi_{mi}-c)^2]\)
with any constant \(c\); the checker uses the midpoint of the
enclosed mean. Since \(\int A_{m,N}\Psi_{mi}\,d\nu=0\), the support
uses sine increments from the equal widths.

For the local loss \(\mathscr D_r\), keep the first 50 terms of
(DV7). Their discarded remainder is nonnegative. Replace each
coefficient by its lower endpoint minimum on each radial panel.
The panel endpoints include the probe boundaries and the boundaries
of \(d_*\), refining a mesh of width \(1/1000\) in \(\sqrt t\)
up to \(t=16\). The other angular coefficients use the values at
endpoints and the maximum of \(e^{-x}x^{n/2}\) at \(x=n/2\) if
the maximum lies in the panel. Enclose the radial price via the
Taylor coefficients of its finite Laguerre polynomial at the panel
midpoint. On each panel use the denominator-120 width triangle
and a second-derivative correction by dependent rounding. If the
one-width expressions have second derivatives bounded below by
\(-B_i\), the upper rounding charge is
\(\sum_i B_i/(8\cdot120^2)\).
This follows from the width-preserving unbiased rounding and the
coordinate variance bounds. The table products use outward-rounded
dyadic integers with an explicit overflow check.

Above \(t=16\), use \(-\mathscr D_r+(153/200)d_*|z|^2\le0\).
The remaining absolute price tails use \(|z_i|\le2/3\), the
Laguerre bound \(|L_j(t)|\le e^{t/2}\), and incomplete Gamma
tail masses for the angular terms, with sine increments bounded
by 2. Finally the directed comparison takes the maximum of the
four vertex bounds from (RP5). The cell is a test of the
joint price construction with a strictly positive margin.
The next two comparisons cover the rest of (RP6).
[Diagonal Taylor coefficients (DV7)](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md#every-angular-diagonal-degree-favors-equal-widths)
· [Cell checker](check_three_cell_radial_angular_price_cell.py)
· [Dyadic cell witness](three_cell_radial_angular_price_cell.json)

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_price_cell.py

## Directed outer cover throughout the band

The rank-one comparison excludes every balanced profile with
\[
 197/250\le r\le4/5,\qquad |\beta_1|>1/125.                       \tag{RP8}
\]
The replay uses (RP5) with \(\zeta=0\) in all four rate slabs.
The radial coefficient \(153/200\) and squared-moment coefficient
\(6781/10000\) can each be multiplied by \((r/(4/5))^2\), because
each degree in \(Q_r\) is at least two and the probe defining
\(\beta_1\) stays fixed. Use the slab upper endpoint for this factor.

Let \(a=\beta_{1,1}\) and \(b'=-\beta_{1,3}\) after sorting the three
label coordinates in decreasing order. Then
\(\beta_1=(a,b'-a,-b')\) and its squared norm is
\(a^2+(b'-a)^2+b'^2\). The directed caps in (RP6) give the rational
polygon
\[
 0\le a\le U_+,\quad 0\le b'\le L_+,\quad
 a\le2b',\quad b'\le2a,\qquad
 U_+=27147/100000,\quad L_+=12423/50000 .
\]
Its vertices are the origin,
\((U_+,U_+/2)\), \((U_+,L_+)\), and \((L_+/2,L_+)\).
Split along the segment from the origin to \((U_+,L_+)\).
Each refinement splits a triangle at its three edge midpoints.
Each leaf either has all vertices in the closed ball
\(|\beta_1|\le1/125\), or has a strictly negative (RP5) bound,
checked at all three vertices with one common price. The squared
norm and fixed-price bound are convex on the triangle.
The replay follows all four children of every nonterminal node.

The support computation for an outer price uses the same positive
polar degrees and joint width constraints as (RP7), with the
following sharper control. Put \(v=q-b\), set \(c\) to the
slab-scaled radial coefficient, write \(g(t)=\xi+\varphi(t)\eta\),
and let \(A_{mi}(t)\) be the coefficient multiplying the sine
increment of label \(i\) at frequency \(m\). The true local
expression is bounded by
\[
 -(1-c)d_*|v|^2+L|v|,\qquad
 L^2=\sum_i\left(|g_i|+\sum_m m\pi |A_{mi}|\right)^2 .
\]
This follows from the width Lipschitz bounds for the sine functions.
For a second bound put
\[
 l_i=g_i-\sum_m m\pi\cos(m\pi/3)A_{mi},\qquad
 H=\tfrac12\sum_m(m\pi)^2\max_i|A_{mi}|.
\]
Taylor expansion at \(b\) gives the upper bound
\[
 -((1-c)d_*-H)|v|^2+|l-\bar l\mathbf1|\,|v|,\qquad
 \bar l=\tfrac13\sum_i l_i .
\]
The checker uses both bounds to constrain every width with
positive local score to a centered cube. When there is a dyadic
cube of radius at most \(1/4\) containing these widths, use its
denominator-144 width lattice and dependent rounding on the
intersection with the plane \(\sum_i q_i=1\). On all other panels
use the full denominator-144 triangle. This restriction applies
to the true expression before dropping the higher positive
diagonal degrees.

For the Laguerre price above \(t=16\), use Cauchy–Schwarz and the
exact integral of the squared Laguerre polynomial, computed from
incomplete Gamma moments. The angular price fields use their true
last constant probe values in the tail. The diagonal contribution
combined with the lower radial row is nonpositive there.
The angular energy constants, width coefficient enclosures and
dependent rounding errors are directed as in (RP7).
The proof uses rational dyadic price data throughout.

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_price_band.py --workers 6

[Outer band checker](check_three_cell_radial_angular_price_band.py)
· [Dyadic prices and complete trees](three_cell_radial_angular_price_band.json.xz)

## A relative angular-price basin

Let \(p(t)\) be a balanced width profile and let \(\beta=\beta_1\) be
the centered label moment in (RP1). For \(197/250\le r\le4/5\),
\[
 X_r(p)<-\frac{69}{1000}|\beta|^2
 \qquad\left(0<|\beta|\le\frac1{50}\right).                       \tag{RP9}
\]
If \(\beta=0\) and \(p\) is nonconstant, (RP1), (RS1), and (RS2)
give \(X_r(p)\le-(1-c)\int d_*|z|^2\,d\nu<0\).

Write \(s=|\beta|>0\), \(e=\beta/s\), \(c=153/200\),
\(\tau=6781/10000\) and \(\varphi=y_1^{\mathsf T}\mathbf L\).
Use the normalized Fourier amplitudes
\[
 a_m(q)=\frac{\sin(m\pi q)}{m\pi},\quad
 d_m=a_m^{\prime}(1/3)=\cos(m\pi/3),\quad
 h_{mi}=a_m(p_i)-a_m(1/3).
\]
For \(n\ge1\) let \(a_n^{\rm row}=b_n\,d\mu_n/d\nu\). For each
\(1\le m\le16\) use the positive operator
\[
 A_mZ(t)=\sum_{\substack{n\le16\n\sim m}}
        a_n^{\rm row}(t)q^\oplus_{n,m}(Z(t)-\mathbb E_{\mu_n}Z),
 \qquad g_m=A_mZ,\qquad
 B=\sum_m d_m^2\langle Z,A_m Z\rangle_\nu.
\]
Here \(Z\) is the same rational step function for all label components
and all frequencies, supported in \(0\le \sqrt t<4\). Its exact
heights and endpoints are in the witness file.

In the identity for the quadratic energy of \(h_{mi}\), retain the
energy of \(h_{mi}-sd_m e_i Z\) after testing with \(sd_m e_i Z\).
For \(n=m=1\), put \(A=\{\sqrt t\le23/100\}\),
\(A^c=\{\sqrt t>23/100\}\), and \(\eta=1/3\).
For every scalar \(g\), restriction of the variance identity to mixed
pairs and the weighted square inequality give
\[
 \operatorname{Var}_{\mu_1}(g)\ge
 (1-\eta)\mu_1(A^c)\int_A g^2\,d\mu_1
 -(\eta^{-1}-1)\mu_1(A)\int_{A^c}g^2\,d\mu_1.
\]
Define
\[
 W(t)=a_1^{\rm row}(t)
 \left((1-\eta)\mu_1(A^c)1_A(t)
             -(\eta^{-1}-1)\mu_1(A)1_{A^c}(t)\right).
\]
Insert the variance lower bound with \(g=h_{1i}-s d_1 e_i Z\).
Discard the remaining positive energies of the residuals. After also
using ordinary balance, \(\int \varphi z\,d\nu=se\), and (RP1),
the result is
\[
 \begin{split}
 X_r(p)&\le s^2\left(\tau-\gamma+B
                  -d_1^2\int WZ^2\,d\nu\right)
                 +\int(-C(t,p)+s\,e\cdot L(t,p))\,d\nu(t),\
 C(t,p)&=\mathscr D_r(t,p)-c d_*|z|^2+W\sum_i h_{1i}^2,\
 L_i(t,p)&=(\gamma\varphi(t)-\xi)z_i
       -2\sum_{m=1}^{16} d_m(g_m(t)-1_{\{m=1\}}W(t)Z(t))h_{mi},
 \qquad \gamma=\frac85,\quad \xi=\frac{17}{50}.
 \end{split}                                                     \tag{RP10}
\]
There is no pointwise smallness assumption on the widths.

Set \(u=\sqrt t\), \(v=\min(u,1)\), and let \(P(t,p)\) be the Euclidean
norm of the centered projection of \(L(t,p)\). In each \(u\) panel with
left endpoint \(u_l\), an upper bound for
\(v(-C+sP)/s^2\) is
\[
 \sup_{y\ge \min(u_l,1)/R}\{-\widetilde C y^2+P y\},
 \qquad \widetilde C=C/v,\quad R=1/50.                           \tag{RP11}
\]
Indeed \(y=v/s\) lies in the enlarged domain. For
\(\widetilde C>0\), the maximum is evaluated at
\(\max\{\min(u_l,1)/R,P/(2\widetilde C)\}\). The supremum is convex
in \((\widetilde C,P)\) because it is a supremum of affine functions.

For \(|z|\le1/20\), use the exact tangent coefficient
\[
 D_0=\frac{1-K_x(-1/2)-cd_*}{v},\qquad x=\frac{r^2t}{1-r^2}.
\]
The diagonal lower loss from nonlinearity is at most
\((2\pi/(3v))\sqrt{\pi x}e^{-x}\sqrt{2/3}\,|z|\); this is the cubic
Taylor remainder using the negative cosine interval of the width
path. For the residual term the bounds
\[
 \frac12-\frac{\pi}{2}\sqrt{2/3}|z|
 \ \le\ \frac{h_{1i}}{z_i} \le\ \frac12+\frac{\pi}{2}\sqrt{2/3}|z|
\]
hold by Taylor when \(z_i\ne0\), with the corresponding derivative
when \(z_i=0\). Multiply the appropriate squared endpoint by a lower
bound on \(W/v\), with the upper endpoint used for negative weight.
The resulting lower bound for \(\widetilde C/|z|^2\) is positive.
For the response, use its exact tangent in \(z\). The error satisfies
\[
 \|h_m-d_m z\|\le
 \begin{cases}
  (m\pi)|z|^2/(2\sqrt2), &3\nmid m,\
  (m\pi)^2|z|^3/(6\sqrt3), &3\mid m.
 \end{cases}
\]
These estimates use \(\sum_i z_i^4=|z|^4/2\) for the centered label
plane and \(\sum_i z_i^6\le |z|^6/3\). The second derivative of \(a_m\)
vanishes at \(1/3\) for \(3\mid m\). These estimates and the unconstrained
quadratic maximum in (RP11) bound this width region.

For \(|z|>1/20\), truncate the positive diagonal losses of (DV7) at
\(n=32\). There is no zeroth-harmonic addition to this truncated cost.
The coefficients \(a_n^{\rm row}/v\) are enclosable by endpoints and
the single possible interior critical point. The cost and response
are each sums of one-width terms. Round dependently to adjacent
denominator-240 widths, retaining the coordinate means and the sum.
Such rounding exists as the convex combination of vertices of the
intersection of the coordinate box with the unit-sum plane. Every
vertex has width entries on the grid, since the total and the
coordinate endpoints are multiples of \(1/240\). Each coordinate
variance is at most \(1/(4\cdot240^2)\), and every rounded triple
has distance at least \(1/20-\sqrt3/240\) from \(b\).

If \(U_C\) is an upper bound on the scalar second derivative of
the normalized truncated cost, its value at the original widths
is at least the averaged nodal cost minus \(3U_C/(8\cdot240^2)\).
The proof uses \(|(a_m^2)^{\prime\prime}|\le2\) and
\(|((a_1-a_1(1/3))^2)^{\prime\prime}|\le6\). The nodal cost uses the
cancellation of its linear term in the sum of widths before enclosing
coefficients. Each coordinate of the response has second derivative
with absolute value at most
\(U_P=\sum_m 2|d_m(g_m-1_{\{m=1\}}WZ)|\,m\pi\).
The norm of the centered response is bounded by the averaged nodal
norm plus \(\sqrt3\,U_P/(8\cdot240^2)\), using the contraction of the
centered projection and convexity of the norm. Deduct and add the
two errors to each node, respectively. By convexity in (RP11), the
maximum over the adjusted nodes bounds the original widths. Where
the adjusted nodal cost fails the positivity test, (RS2) gives
\(\widetilde C\ge ((1-c)(6/25)+\min(0,W/v))|z|^2\). Use
\(|h_{mi}|\le |z_i|\) for the accompanying response bound.

For \(u\ge4\), \(Z=0\) and \(d_*=39/50\). Bound
\(C/|z|^2\) below by \((1-c)(39/50)-|W(4^2)|\). All the
\(a_n^{\rm row}\) with \(n\le16\) are decreasing on this tail,
so each \(|g_m|\) is bounded by the sum of the absolutes of its
individual degree terms at the left endpoint. Use the Gaussian moment
recurrence for the exact polynomial tail norm of
\(\gamma\varphi-\xi\) and the triangle inequality for the remaining
response norm in \(L^2(\nu|_{u\ge4})\).

The directed replay splits the rates into 24 intervals of length
\(1/2000\). It computes the angular step moments by incomplete
Gamma functions and integrates panelwise constants against
\(d\nu/v\). The largest upper bound for the coefficient of \(s^2\)
in (RP10) is below \(-0.06999\).

The default replay checks every rate slab at radius \(1/50\).
The rounded-width calculation encloses the Arb endpoints in binary64
and checks both conversion directions. Binary64 arithmetic is rounded
outward with the adjacent representable numbers. For square roots
the candidate upper is also checked after squaring with downward
rounding.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_price_inner.py
~~~

[Relative basin checker](check_three_cell_radial_angular_price_inner.py)
· [Exact step probe](three_cell_radial_angular_price_inner.json)

## Extension to \(401/500\)

On \(4/5\le r\le401/500\), the same radial probe satisfies
\[
  Q_r\le \frac{7633}{10000}\int d_*|z|^2\,d\nu
             +\frac{139}{200}|\beta_1|^2 .
\]
Use the monotone row transport in (HRP1). The degree-24
balanced Gram test at \(r=401/500\) uses the finite coefficient
\(763/1000\) and supplies the displayed bound after the (DV5) tail.
The local width and angular price enclosures are those of (RP8).
The same price bank gives 109 directed outer leaves on this slab,
with the other four leaves wholly inside \(|\beta_1|\le3/200\).
The quantile caps and the ordinary-balance prices use the same
\(4/5\) probe throughout. By (HRP2) the inner ball has strictly
negative gain except at the equal widths. Together these comparisons
give strict aligned-arc comparison on the entire slab for every
nonconstant balanced width profile.
[Transported radial row and inner comparison (HRP1)–(HRP2)](THREE_CELL_HIGH_RATE_RADIAL_COMPRESSION.md)
