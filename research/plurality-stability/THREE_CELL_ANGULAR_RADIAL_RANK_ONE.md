# Stronger angular radial variance with one additional probe

For \(r=.920,.950\) and angular harmonics \(m=1,2\), the Gaussian
angular radial Dirichlet form dominates a larger multiple of its
weighted variance after retaining one additional radial probe.
The four coefficients and the corresponding dyadic directions
are recorded in the [exact input](three_cell_angular_radial_rank_one.json).
The variance includes all radii.

| Correlation | Harmonic m=1 | Harmonic m=2 | Unprojected coefficient \(1-r^2\) |
| --- | ---: | ---: | ---: |
| \(.920\) | \(.29186\) | \(.30387\) | \(.15360\) |
| \(.950\) | \(.18750\) | \(.19451\) | \(.09750\) |

Each harmonic uses its own probe on the same width profile.

## The full angular row

Use the Bessel kernel \(K_m\), its row \(w_m\), and the measure
\(d\nu(t)=e^{-t}dt\) as in the
[angular radial spectral gap](THREE_CELL_ANGULAR_RADIAL_SPECTRAL_GAP.md).
Set \(d=1-r^2\), \(k=m/2\), \(\kappa=r^2/d\), and \(x=\kappa t\).
The positive Bessel expansion and the beta identity give
\[
 w_m(t)=W(x)=\frac{1}{\Gamma(k)}
             \int_0^x z^{k-1}e^{-z}(1-z/x)^k\,dz
  =\frac{\Gamma(k+1)}{\Gamma(2k+1)}x^k\,{}_1F_1(k;2k+1;-x).
 \tag{RP1}
\]
In the first expression \(W\) is increasing and tends to one.
Substitution \(z=xu\) also shows that \(W(x)/x^k\) is decreasing.

An elementary bound controls the infinite spectral tail. Define
\[
 c_k=\left(\frac{\Gamma(2k+1)}{\Gamma(k+1)}\right)^{1/k},
 \qquad H(x)=\left(\frac{x}{x+c_k}\right)^k.
\]
For \(k=1/2,1\), one has \(c_k=4/\pi,2\), respectively, and
\(k<c_k<2k+1\). The functions \(H,W\) have the same leading term
at zero and both tend to one at infinity. The Kummer equation gives
\[
 \mathcal L W=xW''+(x+1)W'-k^2W/x=0,\qquad
 \frac{\mathcal L H}{H}
  =\frac{k(c_k-k)x+kc_k(c_k-1-2k)}{(x+c_k)^2}.
\]
Thus \(\mathcal L H\) changes sign at most once, from negative
to positive. The derivative of \(x e^x W^2(H/W)'\) is
\(e^x W\mathcal L H\), and \(x e^x W^2(H/W)'\) tends to zero
at the origin by the power expansions. The ratio \(H/W\) first
decreases and can later only increase. Its endpoint limits
are one, giving
\[
 w_m(t)\ge \left(\frac{\kappa t}{\kappa t+c_k}\right)^k,
 \qquad
 \frac1{w_m(t)}\le 1+\frac{kc_k}{\kappa t}.                     \tag{RP2}
\]
The second inequality uses concavity of \((1+s)^k\) for the two
harmonics at issue. [Kummer differential equation](https://dlmf.nist.gov/13.2.E1)

## One probe from a weighted Gram matrix

An orthonormal system in \(L^2(\nu)\) is
\[
 e_j(t)=t^k\sqrt{\frac{j!}{(j+m)!}}\,L_j^{(m)}(t),\qquad j\ge0.
\]
Write \(b_j=r^{k+j}e_j\). The Hille–Hardy identity gives
\(K_m(t,s)=\sum_{j\ge0}b_j(t)b_j(s)\). In the row space
\(L^2(w_m\,d\nu)\), the Markov operator \(P_m\) is the sum
of the positive rank-one operators formed with \(u_j=b_j/w_m\).
[Hille–Hardy formula](https://dlmf.nist.gov/18.18.E27)

Put \(M=\int w_m\,d\nu\), \(\zeta(h)=\int w_m h\,d\nu/M\).
Let \(E\) project off the constants in the row space, let \(U\)
have columns \(E u_j\) for \(0\le j\le J\), and write
\(G=U^*U\). Thus
\[
 G_{ij}=\int\frac{b_i b_j}{w_m}\,d\nu
         -\frac{\int b_i\,d\nu\int b_j\,d\nu}{M}.
 \tag{RP3}
\]
The finite part of the centered Markov operator is \(S=UU^*\).
The remaining positive operator has norm at most
\[
 e_{\rm tail}=\frac{r^{m+2(J+1)}}{1-r^2}
                   \left(1+\frac{kc_k}{m\kappa}\right).
\]
Indeed (RP2) bounds the trace using \(\int e_j^2/t\,d\nu=1/m\).
For this identity expand \(L_j^{(m)}=\sum_{\ell=0}^j L_\ell^{(m-1)}\)
by the Laguerre generating function and use orthogonality under
\(t^{m-1}d\nu\). Dropping the centering projection increases the
tail trace.

For \(L>0\), \(\delta>0\) and any real vector \(v\), suppose
\(G\preceq L I+\delta vv^{\mathsf T}\). Then
\(S^2\preceq L S+\delta(Uv)\otimes(Uv)\).
The inequality \((S-LI)^2\succeq0\) gives
\(S\preceq L I+(\delta/L)(Uv)\otimes(Uv)\).
For a width feature \(h\) this proves
\[
 A_m(h)\ge (1-L-e_{\rm tail})B_m(h)
            -\frac{\delta}{L}
                 \left|\int p_m(t)[h(t)-\zeta(h)]\,d\nu(t)\right|^2,
 \quad p_m=\sum_{j=0}^J v_j b_j .                             \tag{RP4}
\]
Here \(A_m=w_m-K_m\) is used as a quadratic form in \(d\nu\),
and \(B_m(h)=\int w_m|h-\zeta(h)|^2\,d\nu\).
The result holds for vector features by summing the same inequality
over labels.

## Directed replay and implications for prices

The checker encloses \(G\) from above in positive semidefinite
order before taking any pivots. On the first interval use the
decreasing ratio \(W(x)/x^k\). Further intervals use \(W\) at
their left endpoints by monotonicity, including the last infinite
interval. The resulting reciprocal-row polynomial integrals are
incomplete Gamma moments. The upper endpoint for \(M\) uses the
first 500 polar degrees and an explicit geometric tail from
\(b_{n,m}\le1\). Using an upper \(M\) in (RP3) subtracts less
positive semidefinite mass. Every finite pivot is then checked
against the exact dyadic vector in the input. The rounded upper
\(L+e_{\rm tail}\) gives the coefficients in the table.

In the [finite angular variance price](THREE_CELL_D900_ANGULAR_VARIANCE_0920.md),
take the signed tangent of
\(A_m-\alpha B_m+(\delta/L)F_m^2\), with
\(F_m(h)=\int p_m(h-\zeta(h))\,d\nu\)
and \(\alpha\) below the verified coefficient.
Besides the row-weighted sine mean, this needs only the sine
moment against \(p_m\). The additional quadratic depends on the
same profiles as the old mean. Centering \(F_m\) uses that old
mean exactly. For sine features the angular scaling
\(2/(m\pi)^2\) multiplies the whole comparison, including the
new probe price.

In the local width-law relaxation the extra probe's outside
square and its share of the optimized tangent cancel on the
mean profile. Relative to dropping local angular variance,
the remaining debit is \(\alpha\int w_m\,{\rm Var}(h)\,d\nu\),
as in (AR2). Thus a larger \(\alpha\) strengthens the relaxation
at fixed augmented moments. A full comparison needs to bound
those additional moments over the compatible profile space.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_angular_radial_rank_one.py

[Directed checker](check_three_cell_angular_radial_rank_one.py)
· [Dyadic directions and rational bounds](three_cell_angular_radial_rank_one.json)
