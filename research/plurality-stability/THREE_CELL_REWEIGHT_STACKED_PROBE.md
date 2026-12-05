# A dilation obstruction after coupled finite score and tilt tests

At \(r=181/200=.905\) a relaxed Gaussian Hermite field has
formal dilation energy
\[
                        \mathcal A_b>1.1072\cdot10^{-7}.
\]
It has exact balance and label sum, every scalar correlation anchor,
the same value and slope as the simplex at \(r\), radial weighted
Parseval through degree ten, one cubic volume-preserving stationarity
identity, both full affine stability forms, and exact centered-dilation
stationarity. Its local joint correlation–dilation Hessian is negative
definite. It passes 74 finite centered tilts, including anchors through
\(.97\), and both established six-observation conditional score
Gram configurations for all three labels. These constraints alone
therefore leave a branch above the \(2.5\cdot10^{-8}\) entry cap.
An additional conditional upper tilt at \(.985\) and the degree-twelve
radial indicator identity each reject this field.
[Dilation entry cap (DC7)](THREE_CELL_DILATION_CONICAL_ENTRY.md#retaining-the-angular-density-in-the-score-comparison)

## Exact anchor signs and a validated root

Let \(f_i=1_{T_i}\), \(W_n=\sum_i\|\Pi_n f_i\|_2^2\),
and \(\varepsilon=4\cdot10^{-4}\). Define the finite coefficients
\(g_n\) by
\[
  \sum_n g_n q^n=-\varepsilon (q-r)^2
                          \sum_{(m,k)} x_{m,k} q^m(1-q)^k .
\]
The pairs \((m,k)\) and positive centers are the exact decimals
in the checker. The highest modified degree is \(18\). Use
\(\alpha_n=\sqrt{1+g_n/W_n}\) for \(n>0\), \(\alpha_0=1\), and
\(F_i=\sum_n\alpha_n\Pi_n f_i\). All radicands are positive on
the checked root box. By cone symmetry and preservation of the
zeroth degree and label sum, \(\int F_i\,d\gamma_2=1/3\) and
\(\sum_i F_i=1\). Also \(\sum_i\|F_i\|^2=1\) by \(g(1)=0\).
The scalar stability deficit is exactly \(-\sum_n g_n q^n\).
Every other scalar anchor in \((0,1)\) has strict deficit by the
positive coefficients in the display.

Vary the seven entries
\((1,1),(2,1),(3,1),(4,3),(7,1),(10,1),(13,1)\)
within \(10^{-14}\) of their centers, fixing the other seven.
The equations are the zero radial weighted Parseval residual
for \(L_1,\ldots,L_5\), the cubic stream identity (AH7) with
stream function \(t^{3/2}\sin(3\theta)\), and centered-dilation
stationarity. Here \(L_k\) is the degree-\(k\) Laguerre polynomial
and \(t=|x|^2/2\). The radial equations are
\[
  \sum_i\int L_k(t) F_i(x)^2\,d\gamma_2(x)=0,\qquad 1\le k\le5.
\]
Use the normalized polar Laguerre basis at absolute frequency \(m\),
signed by \((-1)^j\) in radial index \(j\). Multiplication by \(t\)
has diagonal \(2j+m+1\) and off-diagonal \(\sqrt{(j+1)(j+m+1)}\).
Apply the resulting finite matrix polynomial \(L_k\) to the
reference coefficients and the finite perturbation. After
subtracting the exact reference residual, all pairings have
at least one modified degree and the other degree is at most
\(18+2k\). This gives exact equations with finite Gaussian inputs.
The cubic equation similarly subtracts the zero simplex value and
uses the degree gaps one and three of the chosen stream. Centered
dilation stationarity follows from (DT5) as
\[
        \sum_n n r^nW_n\alpha_n(\alpha_n-\alpha_{n+2})=0 .
\]
[Existing reweighting identities (RW2)–(RW6)](THREE_CELL_RELAXED_DILATION_OBSTRUCTION.md) ·
[Affine and cubic constraints (AH2)–(AH7)](THREE_CELL_DILATION_SHARED_AFFINE_TEST.md)

Divide the seven equations by \(\varepsilon\) and denote their
vector by \(E\). Propose a fixed rational inverse approximation
\(R\) to \(DE\) at the center \(z_*\), on the indicated seven
coordinates. The directed evaluator bounds
\(\|RE(z_*)\|_\infty<1.126\cdot10^{-15}\) and
\(\sup_{\|z-z_*\|_\infty\le10^{-14}}\|I-RDE(z)\|_\infty<
1.8\cdot10^{-10}\).
Thus \(z\mapsto z-RE(z)\) maps this cube into itself and is a
contraction. The derivative product bound also implies
invertibility of \(R\), so the verified fixed point is an
exact common root. All subsequent tests use enclosures uniform
on this same root box.

## Full affine forms and finite comparisons

The directed lower bound on \(\mathcal A_b\) follows directed from (RW3), as does \(\mathcal A_b-\mathcal B_b>8.964\cdot10^{-9}\). The symmetry equalities (AH2)–(AH4) hold for this degree reweighting by the coefficientwise argument used for (RW1). The \(D_3\) action decomposes the balanced ordinary affine speeds into rotation, dilation and translation-corrected shears. The extra-coordinate block similarly decomposes, with translation rows zero by (AH3). Rotation has \(\mathcal A=\mathcal B\). Both dilation signs follow from \(\mathcal A_b>\mathcal B_b\ge0\). For the two shear blocks the checker establishes
\[
 \|N T_{\sqrt r}(F-f)\|<7\cdot10^{-4},\qquad
                  |\alpha_2/\alpha_1-1|<7\cdot10^{-5}.
\]
These are the hypotheses on the perturbation in the shear proof for (RW1) and (RW5). The original positive margins therefore prove the two full affine forms for this witness. The diagonal degree adjustment preserves the exact label mean and symmetry for every centered dilation, so no mass correction is used in the centered tilt tests.

The Hessian at \((q,c)=(r,1)\) of the difference
\(S_q(F(\sqrt c\,\cdot))-S_q(T)\) is negative definite, with
determinant exceeding \(1.1588\cdot10^{-13}\). For the ten
anchor rates \(.7,.8,.85,.8825,.915,.92,.93,.94,.95,.97\)
use the difference-matching scale \(c=(1-r)/(1-q)\).
Also use six scales \(c\in\{.8,.9,.95,1.05,1.1,1.2\}\)
at each of eight rates \(q\in\{r,.8825,r+.001,r+.005,
r+.01,.94,.95,.97\}\), and the sixteen near-contact tilts
\(q=r\pm.0001,\ c=1+u(q-r)\) with
\(u\in\{-30,-15,-5,-1,1,5,15,30\}\).
The largest certified gain among the resulting 74 tests is
less than \(-6\cdot10^{-15}\). The eight samples at
\(q=r-.0001\) are additional tests of the field. The global
continuation hypothesis supplies only the larger correlations
as conditional anchors.
[Finite centered tilt (DT5)](THREE_CELL_FINITE_ANCHOR_DENSITY_TILT.md#directed-tests-against-the-retained-relaxed-families)

The six full conditional Gram matrices use the two existing geometries of (RW1) and (RW5), each with all three labels. The six observations are restricted to a line, with angle and starting point and increment \((3\pi/4,-.95,.49)\) or \((\pi,-1.225,.545)\), at the scaling specified in the earlier Gram check. Positivity of every leading principal minor is directed; the smallest proved lower bound exceeds \(1.03\cdot10^{-20}\). The earlier two scalar contact-score probes lie strictly between zero and one. The replay encloses these scores from the bivariate Gaussian integral and the exact finite polar polynomials. As in the original Gram check, Gauss quadrature uses the analytic-disk estimate for its Taylor remainder. [Existing core Gram observations](THREE_CELL_RELAXED_DILATION_OBSTRUCTION.md#six-core-observations-suffice-at-the-contact-rate)

## Stronger tests that separate the field

The exact additional difference-matched upper anchors at \(.985\)
and \(.99\) have positive formal gains larger than \(387\) and
\(3372463\), respectively. Both rates are legitimate higher
anchors for a hypothetical rightmost contact at \(r=.905\).
The centered scaling preserves the label means by symmetry.
The degree-twelve radial weighted Parseval residual
\[
            \sum_i\int L_6(t)F_i^2\,d\gamma_2
                    <-1.7989\cdot10^{-6}
\]
is also directed. Every ordinary assignment has zero residual
because \(\sum_i F_i^2=1\) pointwise. Independently, the finite
perturbation of the indicators is a nonconstant polynomial with
a nonzero highest part and violates global indicator bounds.
The field witnesses the limits of the listed finite tests. The
condition on actual assignments across the full contact band
remains open.

## Replay

    .venv/bin/python -B research/plurality-stability/check_three_cell_reweight_stacked_probe.py

The replay checks the exact root contraction, the affine perturbation
inputs, the dilation and Hessian inequalities, every listed centered
tilt, the score enclosures, and the degree-twelve radial residual.
