# A measured radial floor in the contact calibration

Let \(f=1_A\) be an actual ordinary balanced planar three-cell
Gaussian noise-stability maximizer. Use the cyclic projection \(P\),
its discarded field \(H=f-Pf\), and the shared radial probes
\(g_i\), \(i\in\{875,900\}\) of (CH1). Write \(\beta_i^{\rm head}\)
for their vector moments to distinguish them from stationary
prices. Put
\[
  \zeta_i=\int(2-|x|^2) f_i(x)\,d\gamma_2(x),\qquad
  e_*=\zeta/2,\qquad
  \ell_{ik}=r^{-k}\sum_{j=k+1}^{48}\frac{a_{ij}}{j}
       \quad(0\le k<48),
\]
where \(a_{ij}\) are the physical Laguerre coefficients in (CH1).
Let \(L_-\) be the two-by-two Gram matrix of \(\ell_{ik}\) using
only \(1\le k<48\), and put
\[
  \widehat\beta_i=\beta_i^{\rm head}-\ell_{i0}e_*,
  \qquad
  P_{\rm head}=|\zeta|^2+
       4\sum_{\ell=1}^3
        \widehat\beta_{\cdot,\ell}^{\mathsf T}
            L_-^{-1}\widehat\beta_{\cdot,\ell}.
\]
On the band \([.90,.91]\) these quantities satisfy
\[
                  \mathcal A_b\ge r P_{\rm head}
                         \ge 2.73 C(r,\beta^{\rm head}).
                                                               \tag{RF1}
\]
If \(\zeta=0\), the corrected ordinary variation is the
uncorrected dilation variation and gives the stronger bound
\(\mathcal A_b\ge P_{\rm head}\ge7 C(r,\beta^{\rm head})\).
The moments on both sides refer to the same assignment.
The flux \(\zeta\) is exactly the one in (CPQ2).
These lower bounds on the actual dilation energy complement
the upper subtraction in (VM9).
[Shared radial moments (CH1)](THREE_CELL_CYCLIC_RADIAL_HEAD.md#a-shared-radial-energy-ellipsoid)
[Affine forms and the two stability signs (AH1)](THREE_CELL_DILATION_SHARED_AFFINE_TEST.md#all-affine-gram-entries-on-one-hermite-profile)

## Project the actual derivative and retain the flux

Let \(v=T_{\sqrt r}f\) and use the Gaussian number operator
\(N=x\cdot\nabla-\Delta\). The extra-coordinate stability of the
dilation field implies
\[
   \mathcal A_b\ge r\mathcal B_b,\qquad
   \mathcal B_b=\|(N+r^{-1}\Delta)v\|_2^2.
\]
If \(\zeta=0\) the ordinary balanced Hessian gives
\(\mathcal A_b\ge\mathcal B_b\) without the factor \(r\).
Both signs in (AH1) apply to the actual maximizing partition.
The noncyclic part enters through the radial projection of its score.

The radial component of \(H\) is the same width defect
\(z(t)=p(t)-(1,1,1)/3\) as in (CH1).
The radial component of \(Pf\) is constant and contributes
zero to the displayed derivative. For \(j\ge1\) write
\(h_j\) for the radial coefficient of \(v\) at Laguerre
degree \(j\). Set \(d_j=jh_j\), \(d_0=0\), and
\(e_k=r^{-1}d_{k+1}-d_k\). Since
\(N L_j=2j L_j\) and \(\Delta L_j=-2j L_{j-1}\), the
radial coefficients of \((N+r^{-1}\Delta)v\) equal
\(-2e_k\). Nonradial contributions only increase the
squared norm. The constant radial coefficient is
\(-2e_0=-\zeta\), since \(2L_1(t)=2-|x|^2\).
This identifies \(e_0=e_*\).
Recursion then gives
\(d_j=\sum_{k=0}^{j-1}r^{j-k}e_k\), so
\[
 \beta_i^{\rm head}
   =\sum_{j=1}^{48} g_{ij} h_j
   =\sum_{k=0}^{47}\ell_{ik} e_k .
\]
The coefficient simplification uses \(g_{ij}=a_{ij}r^{-j}\).
Remove the known \(e_0\) term and use the Gram projection
bound on \(e_k\), \(k\ge1\), to get
\(\mathcal B_b\ge P_{\rm head}\).
The two restricted lift rows are independent, as follows also
from their exact coefficients at \(k=46,47\).

The quantity \(P_{\rm head}/4\) is the smallest squared norm
of a coefficient sequence matching the two moments and the fixed
coefficient \(e_0\). Dropping that coefficient condition gives the
unconditioned Gram lower bound with \(L_-\) replaced by the full
Gram and the unreduced \(\beta^{\rm head}\).
On 100 rational rate slabs, the checker compares \(4rG(r)\)
from below with \(2.73\) times that full Gram from above.
Similarly \(4G(r)\) dominates \(7L_-(r)\) on the whole band.
Both Grams are decreasing in PSD order as \(r\) increases,
since every summand of each is a nonnegative rank-one
matrix scaled by \(r^{-2k}\) or \(r^{-2j}\). Thus the
endpoint slab directions are valid. Inverting the two-by-two
inequalities proves the last claims of (RF1).
Conditioning on the actual flux can give a larger value
than the unconditioned \(2.73 C\) fallback.

## Correct the volume flux with the measured centroids

Let \(C_{\rm vol}\) have rows \(\int x f_i\,d\gamma_2\).
They span the active plane for an actual global maximizer.
Since \(\sum_i\zeta_i=0\), there is a unique \(w\) satisfying
\(C_{\rm vol}w=\zeta\). The field \(b(x)=x\) has Gaussian
volume flux \(\zeta\), and the translation \(w\) has flux
\(-C_{\rm vol}w\). The field \(b+w\) therefore has zero flux.
The affine identity (AH1) gives
\(\mathcal A_{X,w}=r\mathcal B_{X,w}\) for each field \(X\).
The balanced Hessian on \(b+w\) then yields
\[
 \mathcal A_b\ge r\mathcal B_b+(1-r)\mathcal B_{b+w}.             \tag{RF3}
\]
Indeed expand \(\mathcal A_{b+w}\ge\mathcal B_{b+w}\) and
replace each \(\mathcal A\) term involving the translation.
[Full active centroid rank](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)

Put \(U=T_{\sqrt r}\partial_w f\), and define the measured
radial coefficients of \(U\) as \(2q_k\), with
\[
 q_k=\frac{r^k}{2}\int (w\cdot x)
             L_k^{(1)}(|x|^2/2) f(x)\,d\gamma_2(x).
\]
Here \(L_k^{(1)}\) is the associated Laguerre polynomial
normalized by \(L_0^{(1)}=1\). Gaussian adjunction and
\(L_k-L_k'=L_k^{(1)}\) give the formula. Its constant coefficient
satisfies \(2q_0=\zeta\). Write \(W_i=\sum_{k=1}^{47}\ell_{ik}q_k\)
for the projected translation head, and let \(Q_{\rm rad}\)
be the projection onto \(L_0,\ldots,L_{47}\) in each label.
Use the exact square decomposition of the right side of (RF3).
For \(B=(N+r^{-1}\Delta)v\), it is
\(\|B+(1-r)U\|^2+r(1-r)\|U\|^2\).
Projecting the first norm onto the measured radial coefficients,
then using the two-probe Gram, gives
\[
\begin{split}
 \mathcal A_b\ge {}& r|\zeta|^2
       +4\sum_{\ell=1}^3
        \big(\widehat\beta-(1-r)W\big)_{\cdot,\ell}^{\mathsf T}
              L_-^{-1}
        \big(\widehat\beta-(1-r)W\big)_{\cdot,\ell}\\
      &+4r(1-r)\sum_{k=1}^{47}|q_k|^2
          +r(1-r)\|(I-Q_{\rm rad})U\|_2^2 .                    \tag{RF4}
\end{split}
\]
All terms use one assignment and the unique volume-correcting
translation. The first chaos is in the last complement.
Gaussian adjunction implies the lower bound
\[
 r(1-r)\|(I-Q_{\rm rad})U\|_2^2
 \ \ge\ r^2(1-r)\sum_{j=1}^2\left|
        \int f(x)\big((w\cdot x)x_j-w_j\big)\,d\gamma_2(x)
                      \right|^2 .
\]
This involves only measured second moments. The shifted head
also uses fixed physical polynomials, since
\[
  W_i+\ell_{i0}q_0=\frac12\int(w\cdot x) f(x)
       \sum_{j=1}^{48}\frac{a_{ij}}{j}
              L_{j-1}^{(2)}(|x|^2/2)\,d\gamma_2(x).
\]
The coefficient factors \(r^{k}\) and \(r^{-k}\) cancel
and the partial sum of \(L_k^{(1)}\) is \(L_{j-1}^{(2)}\).
At zero flux \(w=0\), and (RF4) reduces to the full
ordinary Hessian floor \(P_{\rm head}\). For nonzero flux,
the floor is at least the original \(rP_{\rm head}\), by the
weighted square identity on the projected radial subspace.

## Consequence for the shared retained-regret comparison

At a tied maximizing contact with \(S'_r(A)\le S'_r(T)\),
use \(H_{\rm cal}\), \(\tau=S'_r(T)-S'_r(A)\), and
\(\mathcal R\) as in (CPQ9).
The exact identity gives
\[
 H_{\rm cal}-r(4r^2-3)\tau-\frac{r^2}{2(1-r^2)^2}\mathcal R
     \ \ge\ rP_{\rm head} .                                  \tag{RF2}
\]
At zero flux the coefficient is one. The sharper measured
right side from (RF4) also applies. Any valid lower bound on \(\mathcal R\) from
the same assignment can replace \(\mathcal R\) on the
left. For an actual nonsimplex candidate one simultaneously
has \(\mathcal A_b>2.5\cdot10^{-8}\) by (DC7).
An upper comparison below the larger of the simplex entry cap
and the measured floor excludes such a candidate. The measured
floor can be stronger when the radial head energy is large.
[Retained regret (CPQ9–CPQ15)](THREE_CELL_POSITIVE_DILATION_PAIR_CALIBRATION.md#retaining-the-calibration-regret)
[Chart-free entry (DC7)](THREE_CELL_DILATION_CONICAL_ENTRY.md#retaining-the-angular-density-in-the-score-comparison)

At \(r=.905\) on the existing amplitude .15 inner-wide
diagnostic, the unconditioned two-head lower value for
\(r\mathcal B_b\) is approximately \(.02837099\).
Retaining the measured flux raises it to \(.03191847\).
The translated floor from the radial terms of (RF4) is
\(.03449987\), with the first-chaos charge increasing it to
\(.03483872\). This is a directed head computation on the same
nonmaximizing, off-contact template tested in (VM9).
Its volume probe is approximately \(.08214\) in the
floating-point latent diagnostic. The measured floor lies below
that diagnostic value. A uniform upper comparison for actual
tied maximizers remains open.

    .venv/bin/python -B research/plurality-stability/check_three_cell_calibration_radial_floor.py

[Directed band and probe constants](check_three_cell_calibration_radial_floor.py)
