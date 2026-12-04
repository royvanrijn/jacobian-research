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
The remaining verification is a directed upper enclosure of the integral in
(RP5) over enough moment polytopes to exhaust the admissible region
outside (RP3). The radial replay itself does not verify that cover.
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
The directed cover of the rest of (RP6) remains open.
[Diagonal Taylor coefficients (DV7)](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md#every-angular-diagonal-degree-favors-equal-widths)
· [Cell checker](check_three_cell_radial_angular_price_cell.py)
· [Dyadic cell witness](three_cell_radial_angular_price_cell.json)

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_price_cell.py
