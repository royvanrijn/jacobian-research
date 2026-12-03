# Signed spectral pricing of a conditional sine remainder

At the supplied repaired stage nine of the radial bootstrap for
\(\rho=157/200\), the first sine gain can be taken to be \(47/20\).
The directed proof covers every profile satisfying all the live stage
constraints. It uses 2,155 priced boxes, 20 analytic boxes and a
full-metric low-amplitude branch through \(199/1000\). The replay
requires each priced support to be below \(9/4\) and its maximum upper
bound to be below \(281/125\).

Let \(p(y)\) be the radial label fractions, \(p_*=(1/3,1/3,1/3)\)
and \(z=p-p_*\). With the first tilt \(\mu_1\), put
\[
 s_i=\mathbb E_{\mu_1}\sin(\pi p_i),\qquad
 \mu=\mathbb E_{\mu_1}z,\qquad
 R=\mathbb E_{\mu_1}|z|^2,\qquad V=R-|\mu|^2.
\]
Use the first sine numerator
\[
 F=\frac94-|s|^2-\frac{11}{4}R+\frac54|\mu|^2.
\]
The conditional conclusion is \(F\ge(47/20)V\). The stage data follow
the [full tilted residual metric example](THREE_CELL_FULL_TILTED_RESIDUAL_METRIC.md)
and include its additional Gram moments. This result leaves the subsequent
bootstrap updates and optimality at \(157/200\) unresolved.

## SRF1. Shifted residual metric

Let \(H\) be the balanced radial space with the live row weight \(W\).
Let \(B:H\to\mathbb R^n\) be the centered finite radial feature map,
\(K=B^{\mathsf T}B\), and \(\tau\) the adverse threshold after the
omitted spectral tail and relative reserve of \(1/100000\). The
adverse condition on the three labels is
\[
 \sum_i\langle z_i,Kz_i\rangle_H\ge\tau\sum_i\|z_i\|_H^2.
\]
Write \(z_i=Av_i\varphi+e_i\), where \(\varphi\) is the live unit modal
trial, \(e_i\perp\varphi\), \(A\ge0\), and \(\sum_i v_i^2=1\). Relabel
so that \(v\) has angle in \([0,\pi/3]\) in the usual ordered centered
label plane. Let \(P\) project off \(\varphi\), put \(b=B\varphi\) and
\(r=PB^{\mathsf T}b\), and use \(M=\tau I-PKP\) on \(PH\). When
\(M\succeq\delta I\) for \(\delta>0\), completing the square gives
\[
 \sum_i\|e_i-Av_iM^{-1}r\|_M^2
 \le A^2U,\qquad
 U=|b|^2-\tau+\langle r,M^{-1}r\rangle_H .
\]
For an admissible nonzero amplitude, \(U\ge0\). When \(A=0\), the
positive complementary gap forces \(e_i=0\).

For any fixed centered-label field \(h_i=B^{\mathsf T}\alpha_i\),
metric Cauchy–Schwarz gives
\[
 \sum_i\langle h_i,z_i\rangle_H
 \le A(v\cdot c+\sigma),
\]
\[
 c_i=\alpha_i^{\mathsf T}b+\langle Ph_i,M^{-1}r\rangle_H,\qquad
 \sigma^2=U\sum_i\langle Ph_i,M^{-1}Ph_i\rangle_H.
\]
The signed cross term enters the modal coefficient. The gain proof
uses the same residual budget and candidate profile throughout.

## SRF2. Directed Gram and inverse bounds

Put \(G=BPB^{\mathsf T}\) and \(S=\tau I-G\). The compressed feature
Gram \(G\) is the balanced Gram minus \(bb^{\mathsf T}\). The finite
Gram \(G\) and \(PKP\) have the same nonzero eigenvalues. The supplied
positive integer vector \(d\) satisfies the directed inequalities
\[
 \sum_j |G_{ij}|d_j\le(\tau-3/4)d_i .
\]
The row norm of \(\operatorname{diag}(d)^{-1}G\operatorname{diag}(d)\)
therefore bounds those eigenvalues by \(\tau-3/4\). This verifies
\(S\succeq(3/4)I\) and the complementary gap with \(\delta=3/4\).

For two feature coefficient vectors \(u,w\), the required entry is
\[
 \langle PB^{\mathsf T}u,M^{-1}PB^{\mathsf T}w\rangle_H
 =\tau^{-1}\left[u^{\mathsf T}Gw+
       (Gu)^{\mathsf T}S^{-1}(Gw)\right].
\]
For \(a=Gu\), \(b_0=Gw\) and fixed dyadic trials \(x,y\),
\[
 a^{\mathsf T}S^{-1}b_0
 =a^{\mathsf T}y+b_0^{\mathsf T}x-x^{\mathsf T}Sy
 +(a-Sx)^{\mathsf T}S^{-1}(b_0-Sy).
\]
The last term has absolute value at most
\(\|a-Sx\|\|b_0-Sy\|/\delta\). This gives directed, signed entries
for \(u,w\) among \(\alpha_1,\alpha_2,\alpha_3,b\). The proof uses
only the supplied dyadic trials and their checked residuals for this
matrix calculation. It bounds interval squares containing zero by
finite interval multiplication when needed.

## SRF3. Pricing a high-amplitude box

The outer coordinates are the three sine moments, amplitude and
ordered modal angle. On a sine box \(l_i\le s_i\le h_i\), set
\(u=(l+h)/2\). Any signed sine price vector \(\zeta\) yields
\[
 |s|^2\le
 (2u-\zeta)\cdot s-|u|^2+\sum_i((h_i-l_i)/2)^2
 +\sum_i\max(\zeta_i l_i,\zeta_i h_i).
\]
The first term stays inside the radial support integral. For an exact
raw cap \(R_+\), a price \(0\le\eta\le11/4+q\) replaces
\((11/4+q)R\) by \((11/4+q-\eta)R+\eta R_+\). The coefficient
of \(R\) inside the support stays nonnegative.

The remaining prices keep ordinary balance, the exact modal moment,
the live residual norm bound, the signed field in SRF1 and the usual
linearization of the tilted mean square. Ordinary balance cancels
the constant centering term in the integrated field. The residual
density then consists of three fixed polynomials times \(2y e^{-y^2}\).
The outer terms from the modal and field prices share the same angle.
The angular upper bound is taken before evaluating the convex
amplitude dependence at its endpoints.

The inner calculation maximizes over the label triangle at each
radius. It uses the grid and Gaussian tail estimates of the
[profile sine checker](check_three_cell_profile_sine.py).
A signed coefficient \(2u_i-\zeta_i\) of \(\sin(\pi p_i)\) contributes
to the curvature allowance only through its positive part.
The added field is linear in \(z\), so its contribution to triangle
interpolation is zero. Its radial interpolation errors are bounded
by the second derivatives of its Gaussian polynomial densities.
Upper incomplete gamma integrals bound the field tails.

The checked objective is
\[
 |s|^2+(11/4+q)R-(5/4+q)|\mu|^2.
\]
The analytic leaves use the elementary sine raw caps and the
[directed centered sine bound](THREE_CELL_COUPLED_SINE_FLOOR.md).
Their union with the priced leaves covers the entire rational root.
The separate full-metric signed-mean ellipse verifies the same gain
below the amplitude cutoff.

## Replay

Run the following command in the canonical checkout.
```
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_spectral_sine_support.py --workers 8
```

The [compressed receipt](three_cell_signed_spectral_sine_support_verification.json.xz)
contains the exact stage, rational cover, dyadic prices, Gram inverse
witness and source digests. The replay verifies the reference-stage
projection, the low-amplitude branch, the full root, every priced
leaf and its error bound. It runs without a price optimizer or scratch
inputs. The low-amplitude checker uses checked numerical matrix
proposals. To use the result in a bootstrap, pass the exact live state,
rate, stage and reserve to the verifier. These four inputs determine
the conditional scope.
