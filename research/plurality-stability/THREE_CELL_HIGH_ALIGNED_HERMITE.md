# Fixed radial moments and local aligned-arc comparison through \(19/20\)

For \(22/25\le r\le19/20\), one fixed pair of physical
Laguerre probes reduces the radial upper comparison to four centered
label coordinates. On the same interval, every ordinary balanced
width profile with
\[
  \max_i |p_i(t)-1/3|\le 1/2000\quad\text{for almost every }t
\]
has strictly negative aligned-arc gain unless its widths equal \(1/3\).
A second consequence is strictness on a uniform neighborhood of zero
in the fixed joint moment space, with arbitrary pointwise widths.
The common radius on the full band is qualitative.
On \([.88,.90]\), a directed comparison gives an explicit
radius \(1/4000\) for the same two probes.
[Local comparison across the lower band](THREE_CELL_D950_WIDE_SMALL_PRESSURE.md) At \(.95\), a separate pair
has a directed arbitrary-width moment radius \(1/10000\).
[Endpoint local comparison](THREE_CELL_D950_MATRIX_PRESSURE.md)

The radial comparison retains the angular losses. The width comparison
keeps the signed Hermite coefficients of the negative-angle term.
Discarding those coefficients can destroy the small operator gap at
the high end of the band.

[Exact radial objective and arc comparison](THREE_CELL_EXACT_ALIGNED_HESSIAN.md)
· [Heilman, Appendix A, arXiv:2608.00333v1](https://arxiv.org/html/2608.00333v1#A1)
· [Sharp angular diagonal and annular radial compression](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md)

## A fixed two-probe radial comparison

Let \(p_*=(1,1,1)/3\), \(z=p-p_*\), \(d\nu(t)=e^{-t}dt\), and
\[
 \varphi_j(t)=2^{-24}\sum_{n=1}^{80} y_{jn}(19/20)^n L_n(t),
 \qquad
 \beta_j=\int\varphi_j z\,d\nu \quad (j=1,2).
\]
The two integer vectors are fixed throughout the rate band. In the
notation of (SD3), let \(d_\ell(t)\) be the fine lower sharp diagonal
row at the low endpoint \(\ell\). The radial comparison is
\[
 Q_r\le k_\ell\int d_\ell(t)|z(t)|^2\,d\nu
             +\sum_{j,h=1}^{2} (\Theta_\ell)_{jh}\,
                     \beta_j\cdot\beta_h
 \qquad(\ell\le r\le19/20).
\]
Here \(k_\ell\) includes the radial tail. The tighter rows use the
same two probes with a different positive penalty matrix.

| \(\ell\) | Directed coefficient \(k_\ell\) |
| ---: | ---: |
| \(.88\) | \(.996607404\) |
| \(.90\) | \(.971868304\) |
| \(.925\) | \(.943113959\) |
| \(.94\) | \(.929853032\) |
| \(.95\) | \(.923341688\) |

For the wide row the matrix is diagonal with entries
\(13075461/16777216\) and \(970751/4194304\).
The proof uses the balanced reciprocal-row Gram matrix \(G\) in
the upper-rate Laguerres. With \(Y=(y_1,y_2)/2^{24}\), the finite
Gram constraint is
\[
 P=I-Y\Theta_\ell Y^{\mathsf T}\succ0,\qquad
 (k_\ell-\text{tail cap})P^{-1}-G\succ0 .
\]
This is (SD3) with the two quadratic penalties kept jointly. The
positive radial energy increases with \(r\), so the upper-rate
bound and lower-rate row suffice on every whole band in the table.

The point \(.95\) also has a separately chosen degree-100 pair
with coefficient \(.89848\) and penalties \(.69,.126\).

### The exact sharp row requires more than one probe

At \(.95\), the rank obstruction is already present in the
finite Laguerre head of degree 20, even with the full exact sharp
diagonal \(D_*(x)\) of (SD2). For this test use an **upper**
row \(U(t)\ge D_*(r^2t/d)\). At the origin, bound the positive
power series by its endpoint coefficients after removing the
leading \(\sqrt t\). On the finite panels, monotonicity of the
exact row gives upper bounds at the right endpoints. The degree-200
diagonal sum is enclosed there by adding a positive two-parity
geometric tail. The angular coefficient divided by \(\pi^2\)
is bounded by \(27/(2\pi^2)\), since the total positive
binomial weight is at most one. After the last panel use \(U=1\).

Write \(G\) for the balanced reciprocal-\(U\) Gram of
\(\mathcal L(t)=(r^nL_n(t))_{n=1}^{20}\), and let \(B\) have
the two exact tested directions as columns. The checker verifies
\(B^{\mathsf T}(G-I)B\succ0\). For \(v\in\operatorname{ran} B\)
define \(f_v=U^{-1}(v\cdot\mathcal L-\text{reciprocal-row mean})\).
It is balanced. Its row energy is \(v^{\mathsf T}Gv\) and the
finite radial energy is \(|Gv|^2\). For \(v\ne0\),
\[
 |Gv|^2 \ge (v^{\mathsf T}Gv)^2/|v|^2
             > v^{\mathsf T}Gv \ge \int D_*(r^2t/d)|f_v|^2\,d\nu .
\]
Truncate and recenter a basis of this two-dimensional
subspace. The row energies and finite Laguerre moments converge,
so the strict inequality persists on the bounded subspace.
Any one scalar linear probe has a nonzero kernel vector in
that subspace. Embed the vector as balanced label displacements
\((f,-f,0)\), with a sufficiently small common scale to keep
all widths in the simplex. This rules out uniform rank-one
absorption with coefficient at most one against the exact
sharp diagonal. The angular variances are still available
in the aligned-arc comparison.

[Rank obstruction checker](check_three_cell_sharp_radial_rank_floor_095.py)
· [Two degree-20 witnesses](three_cell_sharp_radial_rank_floor_095.json)

    .venv/bin/python -B research/plurality-stability/check_three_cell_sharp_radial_rank_floor_095.py


### Strong compression on wider correlation bands

The sharp diagonal row also gives the following comparisons
with a common coefficient \(c=.9\) across each closed band.
The physical probes are fixed throughout the stated band.

| Correlations | Physical probes | Laguerre head degree | Upper bound on radial tail |
| --- | ---: | ---: | ---: |
| \([.892,.92]\) | 2 | 64 | .000372 |
| \([.892,.95]\) | 3 | 96 | .001353 |
| \([.95,.98]\) | 7 | 208 | .009227 |

For \([\ell,u]\), write each stored physical probe as
\(\varphi_j(t)=2^{-24}\sum_n y_{jn}u^nL_n(t)\).
With \(\beta_j=\int\varphi_j z\,d\nu\) and the stored positive
rational penalties \(\tau_j\), the certified inequality is
\[
 Q_r(z)\ \le\ .9\int d_\ell(t)|z(t)|^2\,d\nu(t)
                        +\sum_j\tau_j|\beta_j|^2
                      \qquad(\ell\le r\le u).
 \tag{HR1}
\]
To verify it, form the finite reciprocal-row Gram matrix at
\(u\), using the fine lower row at \(\ell\). The replay checks
the positive pivots of \(P=I-\sum_j\tau_j y_j y_j^{\mathsf T}/2^{48}\)
and \(c_{\mathrm{head}}P^{-1}-G\), and checks that the finite cap
plus the positive radial tail is below \(.9\). The radial
energy is increasing in \(r\), so the certificate uses one
directed Gram calculation per band. This leaves at least
one tenth of the sharp lower diagonal cost available for
every pointwise width profile. The remaining nonlinear sign
still requires the angular terms and the joint moment
constraints. The interval beginning at \(.95\) includes
known aligned-arc obstructions.
[Directed checker](check_three_cell_wide_radial_rank.py)
· [Fixed probes and tail budgets](three_cell_wide_radial_rank.json)
· [High-rate aligned-arc obstructions](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md)

    .venv/bin/python -B research/plurality-stability/check_three_cell_wide_radial_rank.py

### Retaining the D900 price coordinate

The physical D900 probe also works on the bands below. It preserves
the two-dimensional ordered label-moment polygon and the moment
coordinate of the existing exterior prices. The diagonal reserve and
the penalty are different on each band.

| Correlations | \(c\) | \(\tau\) |
| --- | ---: | ---: |
| \([.910,.920]\) | .995 | 2.3907362 |
| \([.915,.920]\) | .985 | 1.7289189 |
| \([.918,.920]\) | .990 | 1.052323 |
| \(\{.920\}\) | .980 | 1.145707 |

For the column \(v\) representing D900 in the upper-rate basis,
and a centered profile with finite moment column \(y\),
\(y^{\mathsf T}G^{-1}y\le\int d_\ell z^2\,d\nu\) by Bessel's
inequality. Direct comparison in moment coordinates gives the
finite test
\[
  (c-\text{tail cap})G^{-1}-I+\tau vv^{\mathsf T}\succ0.
\]
There is no sign condition on \(I-\tau vv^{\mathsf T}\) in this
test. Adding the certified tail and summing over the labels
proves \(Q_r\le c\int d_\ell |z|^2\,d\nu+\tau|\beta_{\rm D900}|^2\).
The same checker replays these rows. The larger penalties
require corresponding changes in the recentered prices before
this bound can be used in a full exterior comparison.

### The radial rank must grow towards one

Let \(D_*(t)\) be the exact sharp angular diagonal for the
correlation \(r\). Set \(d=1-r^2\). If \(r\ge.9\) and
\[
             2\le N\le \frac{d^{-1/4}}{256},
\]
then the balanced radial comparison against \(D_*\) has a
positive subspace of dimension at least \(N-1\).
The same is true of the paired quadratic comparison
using \(K_0+K_\xi\) and \(D_*+R_\xi\) in (AP4), even with the
additional \(\alpha K_\sigma\) pairing and its row in (AP8),
for \(0\le\alpha\le2/3\).
Consequently neither quadratic comparison can be compressed
with coefficient at most one using fewer than \(N-1\) scalar
radial probes. The probes may depend on the rate. This is
an obstruction to a bounded-rank reduction as \(r\uparrow1\).
[Paired quadratic comparison (AP4)](THREE_CELL_SHARP_ALIGNED_PAIR.md#radial-kernels)

For the diagonal estimate, use the angular representation
of the sharp row with \(x=r^2t/d\) and let \(U\) denote
the circular distance in turns of \(Z+\sqrt{2x}e_1\) from
\(e_1\), where \(Z\) is standard planar Gaussian.
Then \(1-D_*(t)=6\mathbb E G_\dagger(U)\), and
\(G_\dagger(U)=U\) for \(U\le1/3\).
For \(1\le t\le2\) one has \(m=\sqrt{2x}\ge2\).
On \(0\le Z_1\le1,\ 1/2\le |Z_2|\le1\), the angle in radians
is at most \(\arctan(1/2)\) and at least \(1/(6m)\).
The lower bound uses \(\arctan v\ge v/2\) for \(0\le v\le1\).
This event has probability at least \(\phi(1)^2>1/18\).
Since \(G_\dagger\ge0\) everywhere and \(m\le2/\sqrt d\)
on this annulus,
\[
                     1-D_*(t)\ge \frac{\sqrt d}{72\pi}
                                      >\frac{\sqrt d}{256}.
\]

Let \(f\) range over the span of the first \(N\) sines on
\([1,2]\), extended by zero. The radial Laguerres satisfy
\(\int t f'L_j'\,d\nu=j\int fL_j\,d\nu\).
Their normalized derivatives \(\sqrt{t}L_j'/\sqrt j\) are
orthonormal for \(j\ge1\). Bessel's inequality and
\(1-r^{2j}\le jd\) therefore give
\[
  \|f\|_{L^2(\nu)}^2-\langle f,K_0 f\rangle_\nu
   \le d\int t|f'|^2\,d\nu
   \le 55d N^2\|f\|_{L^2(\nu)}^2.
\]
For the last step use the sine derivative bound on the
unit interval and \(2e\pi^2<55\).
Also \(0\le\xi_a\le2\), since \(S_a(h)\le1\) and
\(S_a(b)\ge1/3\). Since \(0\le\sigma_a\le1/2\), the radial kernel
\(K_\xi+\alpha K_\sigma\) lies between zero and \((7/3)K_0\)
pointwise. Its contribution after subtracting the row has
absolute value at most \((7/3)(\|f\|^2-\langle f,K_0f\rangle)\).
The paired form is consequently greater than
\[
    \left(\frac{\sqrt d}{256}-184dN^2\right)\|f\|^2>0
\]
for each nonzero \(f\) in the sine span. The unpaired form
has the same conclusion with the factor \(55\).

The mean-zero condition removes at most one dimension.
If fewer than \(N-1\) probes are kept, there is a nonzero
bounded \(f\) in their common kernel with ordinary mean zero.
The three deviations \((\epsilon f,-\epsilon f,0)\), for
sufficiently small \(\epsilon>0\), satisfy the simplex and
balance constraints exactly. Their positivity in the
quadratic comparison rules out the proposed compression.
This argument concerns the quadratic upper comparisons.
It leaves the nonlinear angular and common-partition losses
available near one.
[Exact sharp row (SD2)](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md#the-sharp-gaussian-row-increases-with-radius)

### Joint feasible moments of the wide pair

For any two label price vectors \(A_j\in\mathbb R^3\) and
any \(b_i\in\mathbb R\), the same balanced profile gives
\[
 \sum_j A_j\cdot\beta_j
 \le \frac13\sum_i b_i
       +\int\max_{i\in\{1,2,3\}} \left(\sum_j A_{ji}\varphi_j(t)-b_i\right)d\nu(t).
\]
The Laguerres have zero mean, and \(\int p_i\,d\nu=1/3\).
The pointwise maximum bounds the weighted sum over the actual
three widths. Thus a single support comparison uses balance and
the common label assignment for both probes.

The checker evaluates twelve exact bounds including four scalar
caps and eight mixed directions. It verifies polynomial dominance
on dyadic radial intervals and integrates the winning polynomial
against \(e^{-t}\) by its exact primitive. On unresolved intervals
it pays the maximum of the enclosed scores. On \(t\ge40\) the
bound \(|L_j(t)|\le e^{t/2}\) gives the analytic tail, as in
(RP6). Simultaneous permutations of the labels preserve every
bound. For example, the common probes satisfy
\(\beta_{1i}\in[-.13739721,.25269693]\) and
\(\beta_{2i}\in[-.34750873,.30704043]\) in addition to the mixed
inequalities. The latter retain constraints such as
\(\beta_{1i}-\beta_{2i}\le.36246539\).

[Radial and moment-support checker](check_three_cell_radial_angular_d950_wide.py)
· [Exact probes, penalty matrices and prices](three_cell_radial_angular_d950_wide.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_d950_wide.py

## Signed Hermite comparison near equal widths

Use the notation of (EA1). Set \(\delta=1/2000\),
\(c=.999995\), \(b=.49725\), \(d=1-r^2\), and \(a=2r\sqrt{ts}/d\).
The checker verifies \(c<\cos(2\pi\delta)\) and
\(-b>\cos(2\pi/3-2\pi\delta)\). Along the segment from equal
widths to a profile satisfying the width cap, the Taylor terms in the
arc gain are bounded above by
\[
 \frac14\sum_i\left[
 e^{-ba}(z_i(t)+z_i(s))^2-e^{ca}(z_i(t)-z_i(s))^2\right].
\]
The linear terms cancel by the label sum. The two coefficient bounds
follow by applying cosine monotonicity on the full Taylor segments
for the sum and the difference of the two widths. After radial
integration this gives
\[
 X_r(p)\le \sum_i\langle z_i,K_r z_i\rangle_\nu
                 -\int D_r(t)|z(t)|^2\,d\nu(t),
\qquad
 K_r(t,s)=\tfrac12 W(e^{ca}+e^{-ba}),\quad
 D_r(t)=\tfrac12\int W(e^{ca}-e^{-ba})\,d\nu(s).
\]

### Normalization and signed spectrum

Write \(x=\sqrt t\), \(\lambda=(1-r^2c^2)/d\), \(u=\sqrt\lambda\,x\),
and \(g(u)=\lambda^{-1/4}x e^{-\lambda x^2/2}z(x^2)\).
Set \(s=r u/\sqrt{1-r^2c^2}\). The row energy in these coordinates,
after division by \(\sqrt\pi r/\sqrt d\), is
\[
 \int_0^\infty R_r(u)|g(u)|^2du,\qquad
 R_r(u)=c\operatorname{erfc}(-cs)+b e^{-(c^2-b^2)s^2}\operatorname{erfc}(bs).
\]
This is obtained by completing the square in the two row integrals.
The function of \(s\) on the right is increasing. Differentiation
and the strict bound \(\operatorname{erfc}(v)< e^{-v^2}/(\sqrt\pi\,v)\)
for \(v>0\) give a positive derivative for \(s>0\).
In particular \(c+b\le R_r(u)\le2c+b\). At each rate slab the
checker steps \(R_{r_-}\) downward in \(u\).
Balance is orthogonality in Lebesgue measure to
\[
 m_r(u)=e^{-\sigma_r u^2/2},\qquad
 \sigma_r=2d/(1-r^2c^2)-1>0 .
\]

Let \(T_q\) denote the Ornstein–Uhlenbeck operator for variance
\(1/2\), conjugated to the Lebesgue space on the whole line.
Its normalized Hermite functions have eigenvalues \(q^j\).
Restriction to the positive half-line in the following formulas
means zero extension of the input. The positive-angle term
of the normalized pairing is \((2/r)T_{rc}\).
For the negative-angle term let \(d_c=1-r^2c^2\),
\(\mu=(1-r^2b^2)/d_c\), and \(\zeta=(c^2-b^2)r^2/(2d_c)\).
It is
\[
 \frac2r M_{e^{-\zeta u^2}}\mathcal U_\mu T_{-rb}
          \mathcal U_\mu^*M_{e^{-\zeta u^2}},
 \qquad
 (\mathcal U_\mu f)(u)=\mu^{1/4}f(\sqrt\mu\,u).
\]
The identities follow from the two Mehler kernels. In particular
the odd reflected terms are negative squares. This decomposition
allows a tail estimate in powers of \(r\) and \(rb\), avoiding
the slower series of unorthogonalized monomials.

### Rate transport and directed Gram comparison

On \([r_-,r_+]\) use \((2/r_-)T_{r_+c}\) for the positive part
by positive spectral monotonicity. Freeze the negative-angle
pairing at \(r_-\), whose kernel before dividing by the row weight is
\[
 B_r(u,v)=\frac{2}{r\sqrt{\pi d_c}}
            e^{-A(u^2+v^2)-Buv},\qquad
 A=\frac{1+r^2c^2}{2d_c},\quad B=\frac{2rb}{d_c}.
\]
An upper bound for \(|\partial_r B_r|\) is the upper prefactor
times \((a_0+a_2(u^2+v^2))e^{-A_{r_-}(u^2+v^2)}\).
Use the endpoint maximum for \(a_0=|rc^2/d_c-1/r|\) and bound
\(a_2=A'+B'/2\) by its upper endpoint. The inequality uses
\(2uv\le u^2+v^2\). The square of the integral norm of the
last Gaussian-polynomial factor is
\[
 \frac{\pi}{4}\left(
   \frac{a_0^2}{2A_{r_-}}+
   \frac{2a_0a_2}{(2A_{r_-})^2}+
   \frac{2a_2^2}{(2A_{r_-})^3}\right).
\]
Divide the resulting Hilbert–Schmidt derivative bound by \(c+b\)
to use the lower row, then multiply by the slab length.

In the Hilbert space with the lower step row, the balance
vectors for \(r\) and \(r_-\) differ by at most
\[
 (\sigma_{r_-}-\sigma_{r_+})
     \left[\frac{\int_0^\infty u^4e^{-\sigma_{r_+}u^2}\,du}
                 {4(c+b)}\right]^{1/2}.
\]
This follows by differentiating \(m_r\) in \(\sigma_r\).
Divide this bound by a lower bound for the \(r_-\) balance-vector
norm, using \(R_{r_-}\le2c+b\). The quotient bounds the
size of the orthogonal correction for a unit vector balanced at \(r\).
Twice the full operator norm bound \(4/[r_-(c+b)]\) times
this quotient bounds the quadratic error of the correction.

After projecting away the \(r_-\) balance vector, write the
finite pairing \(U_+^*U_+-U_-^*U_-\). The Gram blocks
\(G=U_+U_+^*\), \(H=U_-U_-^*\), and \(V=U_+U_-^*\) are exact
polynomial Gaussian moments against the reciprocal step row.
An upper bound \(k>0\) for that signed pairing follows from
\[
 kI-G+V(kI+H)^{-1}V^{\mathsf T}\succ0 .
\]
Indeed the Schur term is the Woodbury formula for comparison
of \(U_+^*U_+\) with \(kI+U_-^*U_-\).
The omitted part has upper norm at most
\[
 \frac{2}{r_-(c+b)}
 \left[(r_+c)^{J+1}+(r_-b)^{M+1}\right].
\]
Subtract the upper tail and the two transport errors from the
chosen cap before checking the finite matrix.

The replay covers 90 exact rate slabs with \(J\le144\),
\(M=18\), and total cap \(.999\). The smallest directed Schur
pivot exceeds \(.049\). Consequently
\[
 X_r(p)\le -\frac1{1000}\int D_r(t)|p(t)-p_*|^2\,d\nu(t)
\]
throughout the stated width box and rate band.

[Directed signed Hermite checker](check_three_cell_high_aligned_hermite.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_high_aligned_hermite.py --workers 8

## Wider pointwise-width basins through .92

Let \(p(t)\in\Delta_3\) be balanced under \(d\nu(t)=e^{-t}dt\), and set \(z=p-(1,1,1)/3\). Suppose
\[
  \operatorname*{ess\,sup}_{t,i}|z_i(t)|\le 2/25.
\]
The independently aligned-arc gain is strictly negative unless \(z=0\) almost everywhere, throughout \([223/250,23/25]=[.892,.920]\). The same comparison holds at the point \(23/25\) with width cap \(1/10\), and at \(19/20\) with width cap \(1/25\). All three retain a relative loss of at least \(1/1000\) with respect to the modified width-box row below.

The width hypothesis is pointwise. Small radial moments alone do not ensure it.

### The four signed-angle exponentials

Use the exact Taylor envelope (EA3). Write \(\delta\) for the width cap, \(A=2\pi/3\), \(x=2\pi\delta\), and let \(a\ge0\) denote the angular kernel's polar parameter. Define
\[
 m(B,H)=2\int_0^1(1-u)\cos(B+Hu)\,du
       =2\frac{(1-\cos H)\cos B+(\sin H-H)\sin B}{H^2}.
\]
It follows from Jensen that the negative Taylor mixture \(\mathcal M_\delta(a)\) in (EA3) is bounded below by \(e^{ac}\) with \(c=m(0,x)\). The positive Taylor mixture has a \(2/3\) share from \(A-xu\) and a \(1/3\) share from \(A+(x/2)u\). On each interval the cosine is monotone. By convexity in the cosine, its exponential lies below the chord through the endpoint cosines. Put
\[
 v_-=\cos(A+x/2),\quad v_0=-1/2,\quad v_+=\cos(A-x),
\]
\[
 w_-=\frac13\frac{v_0-m(A,x/2)}{v_0-v_-},\qquad
 w_+=\frac23\frac{m(A,-x)-v_0}{v_+-v_0},\qquad
 w_0=1-w_--w_+.
\]
Then \(\mathcal P_\delta(a)\le\sum_i w_i e^{av_i}\), with \(w_i>0\). Bounds replace their respective Taylor terms in (EA3), as those terms have opposite signs and squared factors. Put \(b_i=-v_i\). All the parameters used satisfy \(0<|b_i|<c\).

### The monotone row and the signed Hermite comparison

Use the same change of variables with \(d_c=1-r^2c^2\) and \(u=\sqrt{d_c/(1-r^2)}\sqrt t\). Put \(s=ru/\sqrt{d_c}\). The row in the normalized Lebesgue space is
\[
 R_r(u)=c\,\operatorname{erfc}(-cs)+
 \sum_i w_i b_i e^{-(c^2-b_i^2)s^2}\operatorname{erfc}(b_i s).
\]
The row for each pair \((c,b_i)\) is increasing. For \(b_i>0\) this is the strict Mills estimate in the previous signed Hermite argument. For \(b_i<0\), the derivative of the \(b_i\) term has a nonnegative summand \(-2b_i(c^2-b_i^2)s e^{-(c^2-b_i^2)s^2}\operatorname{erfc}(b_i s)\). The other derivative summands in the pair total \(2(c^2-b_i^2)e^{-c^2s^2}/\sqrt\pi>0\). The pair sum with weights \(w_i\) therefore obeys
\[
 R_{\min}=c+\sum_iw_i b_i\le R_r(u)\le
 R_{\max}=2c+\sum_{b_i>0}w_i b_i .
\]
This yields the same reciprocal lower step row at the left endpoint of every slab. Balance is orthogonality to \(m_r(u)=\exp[-(2(1-r^2)/d_c-1)u^2/2]\).

The positive-angle term is \((2/r)T_{rc}\) restricted to the half-line. Each \(w_i\) term is the same scaled and damped conjugate of \((2/r)T_{-rb_i}\) as in the previous proof. Include every degree when \(b_i<0\) in the positive block. When \(b_i>0\), even degrees are positive and odd degrees are negative. With the terms included through degree \(J\) and \(M\), the omitted norm is bounded by
\[
 \frac{2}{r_-R_{\min}}\left[(r_+c)^{J+1}+
    \sum_i w_i(r_-|b_i|)^{M+1}\right].
\]
The upper rate is used in the \(c\) term by positive spectral monotonicity. The \(b_i\)-dependent terms are frozen at the left rate and transported with an absolute Hilbert--Schmidt error.

For that error, write \(A_r=(1+r^2c^2)/(2d_c)\), \(B_{i,r}=2rb_i/d_c\). The absolute prefactor derivative is controlled by \(|rc^2/d_c-1/r|\) and the upper quadratic derivative coefficient is \(2r_+c^2/d_c(r_+)^2+|b_i|(1+r_+^2c^2)/d_c(r_+)^2\). Use Gaussian decay \(A_{r_-}\) for \(b_i>0\) and \(A_{r_-}-r_+|b_i|/d_c(r_+)\) for \(b_i<0\). The latter uses \(2uv\le u^2+v^2\). Each rate derivative bound is integrated in the positive quadrant using the explicit Gaussian moment expression in the previous Hermite checker, then multiplied by \(w_i(r_+-r_-)\). Sum the errors. The transport of the balance plane uses \(R_{\min},R_{\max}\) and the same projection estimate. The full operator norm is at most \(4/(r_-R_{\min})\), since the individual squeezed Hermite operators before weighting have norm at most one.

Finally compute all polynomial Gram blocks after weighted projection onto the left balance plane. If \(G,H,V\) denote the positive, negative and cross Gram blocks, the directed tests are \(kI+H\succ0\) and \(kI-G+V(kI+H)^{-1}V^{\mathsf T}\succ0\), where \(k=999/1000\) less the upper transport and tail errors. For the physical radial measure, the modified width-box row is \(D_r(t)=\frac12\int W_r(t,s)(e^{ac}-\sum_iw_i e^{-ab_i})d\nu(s)\). The resulting signed pairing is bounded by \(999/1000\) of the row norm, yielding the claimed loss. All rows and Gram moments are enclosed in Arb.

The full-band replay uses 56 slabs of width \(.0005\), with
\(J=106\), \(M=18\) and mesh 48. The minimum positive and negative
block pivots exceed \(.04559\) and \(.98321\). The transport bound
is below \(.015725\), and the omitted tail is below \(.00006355\).
At the two rates checked separately the replay uses \(J=144\),
\(M=18\) and mesh 96. The positive-block pivots exceed \(.07002\)
at \(.92\) and \(.00957\) at \(.95\).

[Exact signed Taylor mixture checker](check_three_cell_signed_taylor_width_basin.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_signed_taylor_width_basin.py --workers 2

## Uniform local comparison with arbitrary widths

The compactness argument after (EA4) also applies here.
Put \(w(t)=\sqrt t/(1+t)\) and \(H=L^2(w\,d\nu;\mathbb R^3)\).
The lower bound \(L_r(t,p)\ge c_Iw(t)|p-p_*|^2\) for the exact
centered potential holds throughout our band. The proof of (EA4)
uses the first row term near zero and the even-moment difference of
two exponentials for \(\sqrt t\ge2\). Both give a positive
uniform coefficient on this compact rate interval. The positive
feature tail and the linearized tail remain uniformly summable,
since \(2r/(1+r^2)<1\) throughout the band.

To apply that argument with the new Hessian bound, first take
a bounded balanced direction \(h\) and use the width-box comparison
on \(p_*+s h\) as \(s\to0\). The coefficient of \(s^2\) in the
exact gain is at most \(-\int D_r|h|^2\,d\nu/1000\), where \(D_r\)
is the width-box row above. The inequality extends to balanced
directions of finite exact Hessian row energy by truncation, density
and a compactly supported balance correction.
For a sequence of putative nonnegative gains with \(H\)-norms
tending to zero, the normalized profiles have a weak limit \(h\)
along a subsequence of rates. The positive feature terms converge
to the exact quadratic positive term at \(h\), as in (EA4).
The lower potential bound retains \(c_I(1-\|h\|_H^2)\).
If \(h=0\) that contribution gives strict negativity. If
\(h\ne0\) the strict quadratic deficit at \(h\) gives the
contradiction. Infinite exact Hessian row energy is itself a
contradiction by lower semicontinuity. This gives a uniform
strict comparison on an \(H\)-neighborhood for arbitrary widths.

Finally, an adverse profile with \(X_r\ge0\) satisfies
\[
 (1-k_{.88})\int d_{.88}|z|^2\,d\nu
 \le \Theta_{.88,11}|\beta_1|^2+\Theta_{.88,22}|\beta_2|^2
\]
by the radial comparison, the sharp diagonal and nonnegativity
of the angular variances. The positive lower row
\(d_{.88}\) dominates a positive multiple of \(w\), so sufficiently
small joint moment forces the profile into the \(H\)-neighborhood.
This gives a common joint-moment radius on the whole band.
The [explicit endpoint comparison](THREE_CELL_D950_MATRIX_PRESSURE.md)
uses the degree-100 pair. The [angular variance comparison](THREE_CELL_HIGH_ANGULAR_VARIANCE.md)
controls an obstruction to the distant phase pricing problem.

## Coupling two angular variances to the radial variance

For \(F_m(p)=\sin(m\pi p)/(m\pi)\) componentwise and
\(E_1(p)=9/4-\sum_i\sin^2(\pi p_i)-3|p-p_*|^2/2\), the sharp first-harmonic
inequality (JA7) gives \(E_1\ge0\). For all \(p,q\in\Delta_3\),
\[
 |p-q|^2
 \le \frac{16\pi^2}{27}\sum_{m=1}^2 |F_m(p)-F_m(q)|^2
     +\frac{24}{5}(E_1(p)+E_1(q)).
\]
If both profiles have widths at most \(2/3\), use the sine
difference identities per coordinate with
\(x=\cos^2(\pi(p_i+q_i)/2)\). The sum of the two squared differences,
divided by \(|p_i-q_i|^2\), is at least
\(27[4x+(2x-1)^2]/(16\pi^2)\ge27/(16\pi^2)\). This uses the
minimum sine divided differences at distance \(2/3\).

If a width \(u\ge2/3\) occurs, the other widths sum to \(1-u\).
Their two squared sines have sum at most \(\sin^2(\pi u)\)
by superadditivity of squared sine on the relevant angle interval.
Thus \(E_1\) is at least
\(9/4-2\sin^2(\pi u)-3(u^2+(1-u)^2-1/3)/2\).
This expression is at least \(5/12\) on \([2/3,1]\):
its second derivative is strictly decreasing there, and its
first derivative starts positive and ends negative, so the minimum
is at an endpoint. Now use \(|p-q|^2\le2\).

Integrating against independent draws under any common radial
probability law gives
\[
 \operatorname{Var}(p)\le
 \frac{16\pi^2}{27}\sum_{m=1}^2\operatorname{Var}(F_m(p))
       +\frac{24}{5}\mathbb E E_1(p).
\]
This form retains both angular penalties. Using it to absorb the
second radial moment still requires a comparison of the radial
measures and the diagonal reserve in the regions of large widths.

## D900 exterior comparison at .920

The depth-five subdivision of both .892 moment roots has 2,048
triangles. A floating-point transport test used all 141 direct and
oriented mixture recipes, 3,084 radial quadrature nodes and 1,807
sampled width triples. With the old penalties, none of the 50
raw radial schedules passed the numerical finite Gram test.
The directed tail cap falls from \(.00449623\) at degree 48 to
\(.0000216408\) at degree 80. The frozen penalties still failed.

Inverse-Gram retuning restored numerical radial feasibility, with
probe penalties between \(1.0827\) and \(4.7304\). Recenter the
penalties at the same fixed radial residual templates. The best
sampled price value on each triangle was positive, from
\(+.00164982\) to \(+.03632728\). The latter occurs on the triangle
with vertices \((.27280625,.205665625)\), \((.28241875,.2123)\)
and \((.2761234375,.2123)\). Two fresh 105-iteration price fits,
using the directed point row \(c=.98,\tau=1.145707\) and fixed
radial templates, ended at \(+.02143\) on the old difficult ray
and \(+.02123\) near the far corner. These are sampled pressure
values before any directed bound on the angular response.
They measure how the price bank and the two refits perform.

The separate objective search used the exact polar weights on 77
annuli, with analytic truncation tails below \(2.67\cdot10^{-12}\)
at \(.920\) and \(2.89\cdot10^{-12}\) at \(.950\).
It used eight prescribed moment pairs with norms between \(.00612\)
and \(.34804\), and three starts with free moments at each rate.
All optimizations reached their iteration limits.
At \((x,y)=(.218,.110)\), the attained gains were \(-.01924533\)
and \(-.01549331\), respectively. There was no positive trial.
This numerical search gives no upper bound for the actual objective.

The surviving obligation is an arbitrary-width comparison outside
the signed width basin, using genuinely refitted angular prices on
the fixed D900 polygon or joint prices in the wider probe space.
The [complete joint two-probe corner comparison](THREE_CELL_D900_CORNER_COMPLETE_0920.md) and the [signed binary contrast](THREE_CELL_D900_BINARY_ANNULUS.md) cover the entire worst triangle of this transport test on the same-profile band through \(.920\). The [coverage ledger](THREE_CELL_COVERAGE.md) records the current complement, including the complete central rectangle and the remaining low positive ray. The [binary contrast cap](THREE_CELL_D900_BINARY_CAP.md) covers a separate one-sided moment region through \(.975\). The [mixed width comparison](THREE_CELL_MIXED_WIDTH_TILT.md) allows arbitrary core and tail widths under a measured tilt constraint. At \(.950\), the verified D900-null positive
direction is for the unmodified (AP4) upper quadratic. The sharper
(AP8) comparison retains a cross-label purity pressure, and has
strict coercivity at D900 moment zero when that pressure vanishes.
The exact aligned objective has separate positive witnesses at
\(.9613\) and \(.963\) and requires angular compatibility in that range.
Within the ray first rectangle \([.208,.229]\times[.106,.125]\),
the full [negative second-head branch](THREE_CELL_D900_NEGATIVE_RAY_COMPLETE_0920.md)
and [upper positive branch](THREE_CELL_D900_POSITIVE_RAY_HIGH_0920.md)
now have same-profile comparison across \([.892,.920]\).
Combined with the recentered oblique subset, the remaining ray
conditions are \(x_2>0,\ y_2<.14,\ y_2-(5/9)x_2>-.230\).

[Floating D900 transport](experiment_three_cell_d900_price_transport.py)
· [Floating actual-objective search](experiment_three_cell_d900_actual_head.py)
· [D900-null obstruction and quartic repair](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Angular compatibility at the half-width boundary](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_d900_price_transport.py --degree 48
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_d900_price_transport.py --degree 80
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_d900_price_transport.py --degree 48 --retune
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_d900_actual_head.py .920
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_d900_actual_head.py .950


## Retaining both .920 D900 probes throughout [.892,.950]

Use the two [physical .920 D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md)
as the first two coordinates at every correlation in the band.
For each of the two systems below the
[exact packet](three_cell_d900_retained_radial_heads_0950.json) supplies
additional probes
\[
 b_j(t)=2^{-24}\sum_{n=1}^{96}y_{jn}(.950)^nL_n(t)
\]
and one joint positive definite matrix \(\Theta\).
Let \(\beta_j=\int b_j(t)(p(t)-p_*)\,d\nu(t)\), including the two
physical probes in this notation. Use the same sharp lower row
\(d_\ell(t)\) at \(\ell=.892\) throughout. The following comparison
holds for all ordinary balanced width profiles and all
\(r\in[.892,.950]\).
\[
 Q_r(p-p_*)\le
 c\int d_\ell|p-p_*|^2\,d\nu
       +\sum_{j,h}\Theta_{jh}\,\beta_j\cdot\beta_h .
\tag{FH1}
\]

| Fixed scalar probes | Coefficient \(c\) | Directed Gram pivot lower bound |
| --- | ---: | ---: |
| Two D900 probes and one additional probe | .868 | .00402 |
| Two D900 probes and two additional probes | .768 | .00170 |

For the finite proof write \(G\) for the balanced reciprocal-row Gram
of \(\mathcal L_n=(.950)^n L_n\), \(1\le n\le96\), and \(B\) for the
matrix whose columns express the physical probes in that basis.
The square norm of the finite moment vector in \(G^{-1}\) is at most
the sharp-row energy. In the fixed basis the checker verifies
\[
 c_0G^{-1}-I+B\Theta B^{\mathsf T}\succ0,\qquad
 c_0=c-.001353
\tag{FH2}
\]
and encloses the radial remainder strictly below \(.001353\) times
the same row energy. The positive radial expansion increases with
the rate, so the upper-rate comparison and lower-rate row suffice
throughout this band. The residual in (FH2) retains the full
off-diagonal penalty. Both old physical probes can be used without
transforming their head inequalities.

### A directional exclusion with arbitrary width amplitudes

In the four-probe system, every balanced width profile with
\[
 |\beta_4|^2\ge25\bigl(|\beta_1|^2+|\beta_2|^2+|\beta_3|^2\bigr)
\tag{FH3}
\]
has strict aligned-arc comparison on the entire band whenever its
widths are nonconstant. If \(\beta_4\ne0\), its stability deficit
is at least \(|\beta_4|^2/100\).

Indeed put \(C=B^{\mathsf T}GB\), the balanced reciprocal-row Gram of
these four probes. Applying the moment Gram inequality to these
probes directly gives
\[
 \int d_\ell |p-p_*|^2\,d\nu
      \ge \sum_{j,h}(C^{-1})_{jh}\beta_j\cdot\beta_h .
\]
The sharp angular diagonal loss is at least the row energy on the
left for \(r\ge\ell\). Discarding the other nonnegative angular
losses and using (FH1) therefore bounds the gain above by the
head quadratic with matrix \(\Theta-(1-c)C^{-1}\).
The directed checker verifies that this matrix is bounded above
in positive semidefinite order by
\(\operatorname{diag}(3,3,3,-.13)\).
Under (FH3) its quadratic form is at most \(-|\beta_4|^2/100\).
If all four moments vanish and \(p-p_*\ne0\), (FH1) and the
positive sharp row instead give strict gain at most
\(-(1-c)\int d_\ell |p-p_*|^2\,d\nu\).
The packet gives a balanced rational example with
\(p=(1/3+z,1/3-z,1/3)\) on 24 equal-survival radial intervals.
The dyadic values of \(z\) sum to zero and attain magnitude
greater than \(.28\). The first three scalar moments
\(\int b_jz\,d\nu\) have absolute values below \(10^{-6}\),
and the fourth lies in \((.043,.044)\). Thus (FH3) holds
with strict room and the stability deficit exceeds \(.000036\)
on the entire band for these prescribed widths.

[Directed radial and directional comparison](check_three_cell_d900_retained_radial_heads_0950.py)
· [Exact added directions and penalty matrices](three_cell_d900_retained_radial_heads_0950.json).

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_retained_radial_heads_0950.py
~~~
