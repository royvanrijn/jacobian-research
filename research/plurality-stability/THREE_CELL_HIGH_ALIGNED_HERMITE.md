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
