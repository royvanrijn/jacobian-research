# A two-sided radial support requirement for adverse widths

Fix \(197/250\le r\le4/5\). Let \(p:[0,\infty)\to\Delta_3\) have
ordinary Gaussian balance, write \(z=p-(1,1,1)/3\), and let \(X_r\)
be its exact independently aligned-arc gain. For any nonconstant
profile satisfying \(X_r\ge0\), the width deviation occurs on sets
of positive measure in both \(t<19/100\) and \(t>22/25\).
The tests also give lower bounds on the respective energies.
These comparisons allow arbitrary width amplitudes. The global
comparison remains open for profiles with sufficient deviation
in both regions.
[Exact diagonal–variance representation](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)

## Diagonal loss and its directed lower row

Use \(d\nu(t)=e^{-t}dt\), \(x=r^2t/(1-r^2)\),
\(w(t)=\min(\sqrt t,1)\), and let \(\mathscr D=|z|^2-g_x(p)\)
be the diagonal loss after removal of the radial zeroth harmonic.
Equations (DV2)–(DV3) give
\[
 X_r(p)=-\int\mathscr D\,d\nu
       -\sum_{n\ge1} b_n\operatorname{Var}_{\mu_n}(\Phi_n^+(p))
       +\sum_{j\ge1} r^{2j}\left|\int L_j z\,d\nu\right|^2.         \tag{RS1}
\]
The term \(j=0\) vanishes by balance. Let \(d_*(t)\) be the constant
row on the intervals with successive left endpoints and constants
in this table. The last interval is unbounded, and the endpoints at
positive \(t\) can be assigned either adjacent value.

| Left endpoint \(t\) | \(d_*(t)\) |
| ---: | ---: |
| 0.19 | 0.212 |
| 0.20 | 0.219 |
| 0.25 | 0.254 |
| 0.30 | 0.280 |
| 0.40 | 0.330 |
| 0.50 | 0.370 |
| 0.60 | 0.415 |
| 0.75 | 0.460 |
| 1.00 | 0.525 |
| 1.10 | 0.545 |
| 1.25 | 0.570 |
| 1.50 | 0.610 |
| 1.75 | 0.635 |
| 2.10 | 0.675 |
| 2.50 | 0.700 |
| 3.50 | 0.740 |
| 4.50 | 0.770 |
| 6.00 | 0.780 |

Throughout the rate band,
\[
 \mathscr D\ge
 \begin{cases}
 (6/25)\sqrt t\,|z|^2,&0\le t<19/100,\
 d_*(t)|z|^2,&t\ge19/100.
 \end{cases}                                                     \tag{RS2}
\]
For the first part, the first odd polar degree alone gives
\((3/(2\pi^2))e^{-x}\sqrt{\pi x}\,|z|^2\) by (JA7). The other
angular degrees have nonnegative loss by (DV7). Endpoint
bounds on \(x/t\) and on the exponential give the stated coefficient.
[Sharp first angular diagonal loss](THREE_CELL_JOINT_ANGULAR_ENVELOPE.md#sharp-circular-mass-penalty-for-the-first-moment)

For each interval of the table, enclose its full range of \(x\) on
the given rate band and subdivide in intervals of length at most
\(1/200\). Stop the last interval at \(x=12\) and use (LB3) for
\(x\ge12\). The computed tail upper bound in (LB3) at \(12\) is
less than \(1-0.780\). To check one \(x\) slab, write the angular
diagonal as a nonnegative sum of the diagonal losses \(B_n(p)\)
from (DV7), with weights \(a_n(x)=e^{-x}(2\sqrt x)^n\Gamma(1+n/2)/n!\).
The verifier keeps \(n\le56\) and replaces each \(a_n\) by its
dyadic lower endpoint minimum. Unimodality of \(a_n\) validates this
for the whole slab.

If all widths are at least \(1/4\), the interpolating widths from
\(b\) lie in \([1/4,1/2]\), hence \(K_x(\cos(2\pi p_i))\le e^{-x}\).
Taylor expansion gives \(\mathscr D\ge(1-e^{-x})|z|^2\), and the
coefficient is larger than the listed row bound. Otherwise use
dependent rounding to adjacent widths on the denominator-144 grid,
preserving coordinate means and their sum. For the one-width
expression in the truncated loss minus \(d_*(t)(p_i-1/3)^2\),
an upper second derivative bound is
\(L=2\sum_{n,m>0} a_n^-q^\oplus_{n,m}\), where
\(q^\oplus_{n,m}=2^{1-n}\binom{n}{(n-m)/2}\).
Here \(|(a_m^2)''|\le2\). The lower interpolation deducts
\(3L/(8\cdot144^2)\) because each rounding variance is at most
\(1/(4\cdot144^2)\). Each rounded triple has smallest width at most
\(1/4+1/144\). The smallest directed gap over these triples, all the
slabs, and all the radial table rows exceeds \(0.001518\).
[Exact angular diagonal losses](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md#every-angular-diagonal-degree-favors-equal-widths)
· [Far radial coefficient](THREE_CELL_WEIGHTED_DV6_LOCAL_BASIN.md#pointwise-cost)

## Required energy in the central disk

Set \(T_-=19/100\) and put
\[
 E_{\rm in}=\int_{t<T_-}\sqrt t\,|z|^2\,d\nu,\qquad
 E_{\rm out}=\int_{t\ge T_-}d_*(t)|z|^2\,d\nu .
\]
An adverse profile satisfies \(E_{\rm in}>E_{\rm out}/1600\).
Take the Laguerre probes \(L(t)=(r_{\rm hi}^jL_j(t))_{j=1}^{16}\)
at the upper rate endpoint \(r_{\rm hi}=4/5\). Center them by
\(\beta=\bigl(\int_{t\ge T_-}L/d_*\,d\nu\bigr)/
                 \bigl(\int_{t\ge T_-}1/d_*\,d\nu\bigr)\).
The ordinary balance allows subtracting this constant price for the
full profile. Decreasing the rate only reduces the exact squared
radial moments, since the Laguerre probes change by a factor
\((r/r_{\rm hi})^j\) in each degree. The two centered Gram norms obey
\[
 \left\|\int_{t\ge T_-}\frac{(L-\beta)(L-\beta)^{\mathsf T}}{d_*}\,d\nu\right\|
             <0.940648,\qquad
 \left\|\int_{t<T_-}\frac{(L-\beta)(L-\beta)^{\mathsf T}}{\sqrt t}\,d\nu\right\|
             <1.171319 .
\]
The checker uses \(u=\sqrt t\), exact incomplete Gaussian moments,
even trace powers of a dyadic midpoint, and the Frobenius norm
of the matrix entry radii. All cost weights are constant in \(t\)
or constant times \(u\). The radial remainder uses (DV5) with
\(\epsilon_{16}<0.001916\) and
\(\sup_{t\ge T_-} w/d_*<2.283106\).
If \(E_{\rm in}\le E_{\rm out}/1600\), the finite part of the positive
radial moment in (RS1) is at most
\((\sqrt{0.940648}+\sqrt{1.171319/1600})^2 E_{\rm out}\), by the
triangle inequality across the two regions. After adding the
remainder it is less than \(0.998238 E_{\rm out}\) using the
directed constants. Discarding all angular variances in (RS1)
already yields a strict comparison on this regime.
For profiles supported entirely in the exterior,
the same Gram comparison with the unweighted remainder
\(r_{\rm hi}^{34}/\min d_*\) yields the bound \(0.943040\).

## Required energy outside the larger disk

Let \(T_+=22/25\). Define a nonnegative inside cost weight
\(D_+(t)=w(t)q_+(t)\) for \(t\le T_+\) as follows.
Take the right side coefficient of (RS2), and add the angular
coefficient
\[
 \sum_{n=1}^{24} a_n(x)q^\oplus_{n,m_n}\,c_{m_n}\,
            \frac{\Gamma(1+n/2,T_+/d)}{\Gamma(1+n/2)},\qquad
 d=1-r^2,\quad
 m_n=\begin{cases}1&n\ \mathrm{odd},\2&n\ \mathrm{even},\end{cases}
 \quad c_1=1/12,\quad c_2=1/75.                                  \tag{RS3}
\]
Here \(D_+\) is the checker lower row for this sum and diagonal
coefficient, using panels in \(u\) of length at most \(1/100\), split
at the original diagonal row boundaries. In (RS3) use \(d=1-(4/5)^2\)
for a uniform lower bound on the incomplete gamma factor and bound
the monomial and exponential factors of \(a_n(x)\) separately.
The lower row \(q_+\) is bounded below by \(0.274044\).

For each width \(p_i\le1/3\), the first sine has derivative
at least \(1/2\) between \(p_i\) and \(1/3\). The negative deviations
carry at least one third of \(|z|^2\): their masses sum to the positive
deviation mass and there are at most two nonzero components of one
sign. This gives
\(\sum_i|\Delta a_1(p_i)|^2\ge |z|^2/12\).
For \(p_i\ge1/3\), the second sine departure has magnitude at
least \((p_i-1/3)/5\). On \([1/3,1/2]\) use its derivative,
which is at most \(-1/2\). Above \(1/2\) use the nonpositive
sine and \(p_i-1/3\le2/3\). The positive deviations also carry
at least one third of \(|z|^2\).
Consequently \(\sum_i|\Delta a_2(p_i)|^2\ge |z|^2/75\).
For a width deviation supported on \(t\le T_+\), Cauchy–Schwarz
gives
\(\operatorname{Var}_{\mu_n}\Delta a_m
   \ge\mu_n((T_+,\infty))\int_{t\le T_+}|\Delta a_m|^2\,d\mu_n\).
This gives exactly the retained variance cost in (RS3).

Put
\(E_+=\int_{t\le T_+} D_+(t)|z|^2\,d\nu\) and
\(O_+=\int_{t>T_+}|z|^2\,d\nu\).
Every nonconstant adverse profile has \(O_+> E_+/500000\).
To see this for a general profile, split its angular departure
into inside and outside contributions. In a retained angular
variance, let \(a\) and \(b\) be their respective centered
vectors. Use
\(\|a+b\|^2\ge(99/100)\|a\|^2-99\|b\|^2\).
The second square is at most the uncentered outside square,
and \(|\Delta a_m|\le|z|\).
For either \(m=1\) or \(m=2\), the nonnegative sum
\(\sum_{n\ge1}a_n(x)q^\oplus_{n,m}\) is twice the Fourier coefficient of
the angular transition density \(K_x\), hence at most \(2\).
Thus the negative outside variance allowance is at most
\(396O_+\). The cost in (RS1), including (RS3), is at least
\((99/100)E_+-396O_+\).

For the radial bound center the Laguerre probes by the price
\(\beta=\bigl(\int_{t\le T_+}L/D_+\,d\nu\bigr)/
                 \bigl(\int_{t\le T_+}1/D_+\,d\nu\bigr)\).
The finite centered Gram norm inside is enclosed below \(0.970842\).
The checker gives \(\|\beta\|<0.906584\).
By the triangle inequality and radial orthonormality the norm
outside, with no weight, is at most
\((r_{\rm hi}/\sqrt{1-r_{\rm hi}^2}+\|\beta\|)^2\).
For the infinite remainder split (DV5) using the lower bound on
\(q_+\) inside and \(w\le1\) outside. If \(O_+\le E_+/500000\),
the resulting sum of the full radial upper bound and the outside
variance allowance is below \(0.984877 E_+\).
It cannot pay the inside cost \((99/100)E_+\).
For the strictly inner-supported case, keeping the full variance
lower bound gives the enclosed positive radial norm \(0.977832\)
relative to \(E_+\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_support_pressure.py

[Directed checker](check_three_cell_radial_support_pressure.py)
