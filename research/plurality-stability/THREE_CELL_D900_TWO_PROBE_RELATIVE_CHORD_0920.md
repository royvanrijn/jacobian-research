# Two-probe relative chords through .920

The [relative noise chord](THREE_CELL_D900_RELATIVE_NOISE_CHORD.md)
joins two endpoint comparisons with a debit proportional to the
squared D900 moment. Its adverse width budget uses one physical
probe. Near .920 that budget degenerates: in a floating search over
the probe coefficient, the single-probe radial comparison found no
coefficient \(c<1\) at the right endpoint .920. This observation is not
directed and is not used below. Pinning the second physical
probe as well restores a strict budget on the whole band. The
resulting chord charges an endpoint reserve proportional to
\(b_1^2\) and \(b_2^2\), with no absolute term. The fitted upper bounds
near the simplex also decay like these squared moments. An absolute
join cost of order \(10^{-4}\) is therefore no longer required near the
simplex.

## Setting

Use the two physical moment vectors of the
[joint .920 moment region](THREE_CELL_D900_JOINT_MOMENT_0920.md):
\(\beta_1\) from the D900 probe defined at .90 and \(\beta_2\) from the
second probe defined at .92. Put \(b_a=|\beta_a|\). Both probes are fixed
functions of the radius, independent of the correlation. For a fixed
nonconstant ordinary balanced width law \(p\) let \(z=p-1/3\),
let \(X_r(p)=B_r(p)-S_r(T)\) be the independently aligned-arc gain, and
let \(u(r)=\sqrt{1-r^2}/r\).

Split \([.892,.920]\) into the eight slabs \(I_k=[r_k,r_{k+1}]\) with
\(r_k=.892+.0035k\), \(k=0,\ldots,8\). On \(I_k\) let \(D_k\) be the sharp
lower row at \(r_k\) and \(J_k=\int D_k|z|^2\,d\nu\).

## Two-probe adverse budget

**TP1.** On each slab the radial energy satisfies
\[
  Q_r(z)\le c_kJ_k+\tau_{k1}b_1^2+\tau_{k2}b_2^2,
  \qquad r\in I_k,
\]
with the rational witnesses below. Consequently, if \(X_r(p)\ge0\) for
some \(r\in I_k\), then
\[
  J_k\le \frac{\tau_{k1}b_1^2+\tau_{k2}b_2^2}{1-c_k}.            \tag{TP1}
\]

| Slab | \(\tau_{k1}\) | \(\tau_{k2}\) | \(c_k\) | Budget for \(J_k\) |
| --- | --- | --- | --- | --- |
| \([.892,.8955]\) | .7 | .5 | .710 | \(\tfrac{70}{29}b_1^2+\tfrac{50}{29}b_2^2\) |
| \([.8955,.899]\) | .7 | .5 | .725 | \(\tfrac{28}{11}b_1^2+\tfrac{20}{11}b_2^2\) |
| \([.899,.9025]\) | .8 | .5 | .728 | \(\tfrac{50}{17}b_1^2+\tfrac{125}{68}b_2^2\) |
| \([.9025,.906]\) | .8 | .5 | .740 | \(\tfrac{40}{13}b_1^2+\tfrac{25}{13}b_2^2\) |
| \([.906,.9095]\) | .8 | .5 | .755 | \(\tfrac{160}{49}b_1^2+\tfrac{100}{49}b_2^2\) |
| \([.9095,.913]\) | .8 | .5 | .791 | \(\tfrac{800}{209}b_1^2+\tfrac{500}{209}b_2^2\) |
| \([.913,.9165]\) | .9 | .5 | .785 | \(\tfrac{180}{43}b_1^2+\tfrac{100}{43}b_2^2\) |
| \([.9165,.920]\) | 1 | .5 | .799 | \(\tfrac{1000}{201}b_1^2+\tfrac{500}{201}b_2^2\) |

*Proof.* This is the rank-two case of the
[radial row comparison](THREE_CELL_RADIAL_ANGULAR_PRICES.md).
Write \(y_1,y_2\) for the two probes in the Laguerre basis of the
annular radial Gram at \(r_{k+1}\), with degree 64. Put
\(W=I-\tau_{k1}y_1y_1^{\mathsf T}-\tau_{k2}y_2y_2^{\mathsf T}\). Directed
positive pivots give \(W\succ0\) and \(A\preceq(c_k-\epsilon)W^{-1}\),
where \(A\) is the Gram with respect to \(D_k^{-1}d\nu\) and \(\epsilon\)
is its exact tail allowance. Then
\[
  Q_r(z)-\tau_{k1}b_1^2-\tau_{k2}b_2^2
   =\sum_i\Big|W^{1/2}\!\int\mathbf L z_i\,d\nu\Big|^2
   \le c_kJ_k .
\]
The lower row at the left endpoint and the Gram weights at the right
endpoint are valid on the whole slab, as in the one-probe comparison
on \([.888,.890]\). The aligned gain satisfies \(X_r(p)\le Q_r(z)-J_k\),
which gives (TP1). \(\square\)

In particular TP1 alone excludes a nonconstant adverse law with
\(\beta_1=\beta_2=0\).

## Relative chord on each slab

**TP2.** Let \(M_-,M_+\ge0\) with \(S_{r_k}(T)-B_{r_k}(p)\ge M_-\) and
\(S_{r_{k+1}}(T)-B_{r_{k+1}}(p)\ge M_+\). If
\[
  \Big(\sqrt{u(r_k)M_-}+\sqrt{u(r_{k+1})M_+}\Big)^2
    >\kappa_k\,\frac{\tau_{k1}b_1^2+\tau_{k2}b_2^2}{1-c_k},       \tag{TP2}
\]
then \(X_r(p)<0\) on the open slab, and also at each endpoint whose
reserve is positive.

| Slab | Hermite degrees | Radial | Nonradial | Spectator | Sum | \(\kappa_k\) |
| --- | --- | --- | --- | --- | --- | --- |
| \([.892,.8955]\) | 14 | 3.452 | 19.542 | 6.073 | 29.067 | .00140 |
| \([.8955,.899]\) | 14 | 3.533 | 20.913 | 6.196 | 30.642 | .00150 |
| \([.899,.9025]\) | 14 | 3.636 | 22.377 | 6.325 | 32.338 | .00161 |
| \([.9025,.906]\) | 14 | 3.788 | 23.914 | 6.461 | 34.163 | .00173 |
| \([.906,.9095]\) | 16 | 3.934 | 25.691 | 6.624 | 36.249 | .00187 |
| \([.9095,.913]\) | 16 | 4.073 | 27.735 | 6.786 | 38.594 | .00203 |
| \([.913,.9165]\) | 16 | 4.204 | 30.000 | 6.947 | 41.151 | .00222 |
| \([.9165,.920]\) | 18 | 4.328 | 32.433 | 7.118 | 43.880 | .00242 |

*Proof.* Repeat the proof of
[UC1](THREE_CELL_D900_RELATIVE_NOISE_CHORD.md) on \(I_k\), with the
row \(D_k\) in place of the row at .888. The scaled deficit
\(G(u)=u[S_r(T)-B_r(p)]\) has three curvature contributions that can
be positive:

- The radial Hermite degrees contribute at most the radial charge
  times \(Q_r(z)\).
- The nonradial degrees contribute at most the nonradial charge times
  \(J_k\).
- The spectator remainder contributes at most the spectator charge
  times \(J_k\).

The Hermite degree count \(N\) satisfies \(Nu(r_{k+1})^2>3\), so every
higher degree has nonnegative scaled curvature. For each
angular frequency \(m\le N\) a separate rational cap bounds the
largest eigenvalue of the weighted Laguerre Gram by positive pivots.
The width sine quotient is summed on 6000 panels of the scalar width
interval. The spectator bound uses the same joint angular and radial
grid and analytic tail as UC1, with the ratio of \(R\) to the row
\(D_k\).

Suppose \(X_r(p)\ge0\) at some point of the open slab. Then (TP1)
bounds \(J_k\), and \(Q_r(z)\le c_kJ_k+\tau_{k1}b_1^2+\tau_{k2}b_2^2\)
has the same bound. Hence \(G''\) is at most the summed charge times
the budget on all of \(I_k\). That bound times half the squared
length of \(u(I_k)\) is below
\(\kappa_k(\tau_{k1}b_1^2+\tau_{k2}b_2^2)/(1-c_k)\). Interpolating below
the chord and minimizing over the relative position, as in UC1,
gives \(G>0\) on the open slab under (TP2), a contradiction. A
positive reserve gives strictness at its own endpoint directly.
\(\square\)

## Equal reserves on the whole band

**TP3.** Let \(p\) be a nonconstant ordinary balanced width law
satisfying, at each of the nine rates \(r_k\),
\[
  X_{r_k}(p)\le-\Big(\frac{7}{1000}b_1^2+\frac{7}{2000}b_2^2\Big). \tag{TP3}
\]
Then \(X_r(p)<0\) for every \(r\in[.892,.920]\).

*Proof.* If \(b_1=b_2=0\), apply TP1. Otherwise put
\(M_\pm=\frac{7}{1000}b_1^2+\frac{7}{2000}b_2^2>0\) in TP2. The checker
verifies
\(\tfrac{7}{1000}(\sqrt{u(r_k)}+\sqrt{u(r_{k+1})})^2>\kappa_k\tau_{k1}/(1-c_k)\),
and the corresponding strict inequality for \(\tfrac{7}{2000}\) and
\(\tau_{k2}\), on each slab. \(\square\)

The last slab nearly saturates both coefficients. The required
equal-end reserve on \([.892,.8955]\) is about four times smaller.

## Single-probe budgets on the lower slabs

On the first four slabs the first probe alone already gives a strict
radial budget. The resulting chord needs no reserve in \(b_2\).

**TP4.** For \(k=0,1,2,3\) the radial energy satisfies
\(Q_r(z)\le c_k'J_k+\tau_k'b_1^2\) on \(I_k\), with the witnesses
below. If \(M_\mp\ge0\) are endpoint reserves as in TP2 and
\[
  \Big(\sqrt{u(r_k)M_-}+\sqrt{u(r_{k+1})M_+}\Big)^2
     >\kappa_k\frac{\tau_k'}{1-c_k'}\,b_1^2,                    \tag{TP4}
\]
then \(X_r(p)<0\) on the open slab, and at each endpoint with a
positive reserve.

| Slab | \(\tau_k'\) | \(c_k'\) | Budget for \(J_k\) | Chord debit |
| --- | --- | --- | --- | --- |
| \([.892,.8955]\) | .7 | .906 | \(7.4468\,b_1^2\) | \(.0104255\,b_1^2\) |
| \([.8955,.899]\) | .7 | .913 | \(8.0460\,b_1^2\) | \(.0120690\,b_1^2\) |
| \([.899,.9025]\) | .8 | .922 | \(10.2564\,b_1^2\) | \(.0165128\,b_1^2\) |
| \([.9025,.906]\) | .9 | .932 | \(13.2353\,b_1^2\) | \(.0228971\,b_1^2\) |

*Proof.* Repeat the proof of TP1 with \(\tau_{k2}=0\). The directed
pivots of \(W=I-\tau_k'y_1y_1^{\mathsf T}\) and
\((c_k'-\epsilon)W^{-1}-A\) are positive. The curvature charges of
TP2 do not depend on the budget. Replace the budget in the proof of
TP2 by \(\tau_k'b_1^2/(1-c_k')\). \(\square\)

A control in the checker rejects \(c=.9\) with \(\tau=.7\) on the
first slab. For equal endpoint reserves on the four slabs, the
required coefficients of \(b_1^2\) are about
\(.0052,.0061,.0086\) and \(.0121\).

**TP5.** Let \(p\) be a nonconstant ordinary balanced width law with
\(X_r(p)\ge0\) for some \(r\in I_k\), \(k\le3\). Then
\(b_2<\rho_kb_1\), with \(\rho_k=2.72,\ 2.821,\ 3.184,\ 3.612\).

*Proof.* Let \(U\) be the Gram matrix of the two physical probe
functions in \(L^2(D_k^{-1}d\nu)\). In the degree-64 basis of TP1 it
is \(U=P^{\mathsf T}AP\), where the columns of \(P\) are the two
probes. For each label \(i\) and each \(c\in\mathbb R^2\),
\[
  \int D_k|z_i|^2\,d\nu\ \ge\ 2c^{\mathsf T}(\beta_{1i},\beta_{2i})
     -c^{\mathsf T}Uc ,
\]
by completing the square with \(c_1\varphi_1+c_2\varphi_2\).
Maximize over \(c\) and sum over the labels. With
\(\mu=U_{12}/U_{11}\) and \(\lambda=U_{22}-U_{12}^2/U_{11}\), this gives
\(b_1^2/U_{11}+|\beta_2-\mu\beta_1|^2/\lambda\le J_k\). TP4 bounds
\(J_k\) by \(\tau_k'b_1^2/(1-c_k')\). The checker encloses \(U\) and
verifies
\(|\mu|+\sqrt{\lambda(\tau_k'/(1-c_k')-1/U_{11})}<\rho_k\).
\(\square\)

This is the analogue of (RF1) with the TP4 budget in place of the
competitive energy bound. It shrinks the admissible second head by
a factor of about 2.5. The two-probe budget (TP1) gives no such cap,
since its coefficient of \(b_2^2\) exceeds \(1/\lambda\).

## Use in the residual roots

A fixed-price certificate on a moment cell has the form
\(X_r\le U+\eta\cdot\beta+\beta^{\mathsf T}\Theta\beta\). When
\(\Theta\succeq0\), adding \(\tfrac{7}{1000}b_1^2+\tfrac{7}{2000}b_2^2\)
preserves convexity. TP3 then reduces each polygonal cell to nine
fixed-rate vertex comparisons with this quadratic penalty, and
requires no chord curvature allowance. The former squared-rate and
standard chords require an absolute deficit of order \(10^{-4}\) to
\(10^{-3}\). Fitted uppers near the simplex shrink with \(|\beta|^2\), so
those joins cannot be used there.

The relative chord covers every fixed balanced width law on the
band, not only the residual roots. It does not supply the fixed-rate
reserves themselves.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_two_probe_relative_chord_0920.py --workers 8

[Directed two-probe budgets, curvature charges and reserves](check_three_cell_d900_two_probe_relative_chord_0920.py)
