# Centered conditional variance and balanced swaps in the pair calibration

Keep the notation of the positive dilation-pair calibration. Thus
\(r\in[.90,.91]\), \(h^2=d=1-r^2\), \(Y\mid X=x=rx+hZ\)
with standard planar Gaussian \(Z\), and \(a=|x|^2,\ b=|Y|^2,\ c=x\cdot Y\).
Use the same ordinary assignment \(f=1_A\) in
\[
 p_i(x)=\Pr(Y\in A_i\mid X=x),\qquad
 g_i(x)=\mathbb E[(a-c,b-c)1_{A_i}(Y)\mid X=x],\qquad
 V_i(x)=\mathbb E[((a-c)^2+(b-c)^2)1_{A_i}(Y)\mid X=x].
\]
The following pointwise variance bounds themselves hold for every measurable
planar \(A\) and all \(0<r<1\).

## A reserve for the conditional variance in CPQ15

Set \(s=|x|\) and, for \(s>0\), use coordinates with \(x=(s,0)\).
The random variable \(a-c=s^2-sY_1\) is Gaussian with density at most
\(1/(\sqrt{2\pi}s h)\). The density of
\(b-c=|Y-x/2|^2-s^2/4\) is at most \(1/(2h^2)\). Indeed the
preimage of an interval of length \(u\) is an annulus of area at most
\(\pi u\), while the planar conditional density is at most
\(1/(2\pi h^2)\).

A subprobability of mass \(p\) with density bounded by \(L\) on the
line has \(\int(z-m)^2\ge p^3/(12L^2)\) for any center \(m\).
The mass in \([m-t,m+t]\) is at most \(2Lt\), and integrating
\(2t(p-2Lt)_+\) gives the formula. Apply this bound to the two scalar
pushforwards of the subprobability on \(Y\in A_i\), taking the actual
conditional means as centers. The mean-square term from both coordinates
is precisely the perspective integrand. This gives
\[
 \frac{V_i}{h^4}\ \ge\ \frac{|g_i|^2}{h^4p_i}
       +K_3(x)p_i^3,\qquad K_3(x)=\frac13+\frac{\pi |x|^2}{6h^2}.
 \tag{CV1}
\]
At \(s=0\) the first coordinate is zero and the radial term remains
valid. At \(p_i=0\) the mean term is interpreted as zero.

There is also a joint small-ball bound. Given \(a-c\) and \(x=(s,0)\),
\(b-c=Y_2^2+\text{constant}\), with \(Y_2\sim N(0,h^2)\)
independent of \(Y_1\). Its probability in an interval of length \(u\)
is at most \(\sqrt{2/\pi}\sqrt u/h\), since the density of \(Y_2^2\)
is decreasing and the interval beginning at zero is maximal. The
vertical section of a radius-\(\tau\) disk centered anywhere in the
two score-moment coordinates at horizontal offset \(t\) has length
\(2\sqrt{\tau^2-t^2}\). Multiplying by the bound on the density of
\(a-c\) and integrating over \(|t|\le\tau\) yields
\[
 \Pr\bigl(|(a-c,b-c)-z_0|\le\tau\mid X=x\bigr)
    \le \frac{C_*}{s h^2}\tau^{3/2},\qquad
 C_*=\frac{\sqrt2}{\pi}\int_{-1}^{1}(1-u^2)^{1/4}\,du .
\]
Integrating the squared lower quantile
\((vsh^2/C_*)^{4/3}\) for \(0\le v\le p_i\), with
\(z_0=g_i/p_i\), gives a second centered-variance bound
\[
 \frac{V_i}{h^4}\ \ge\ \frac{|g_i|^2}{h^4p_i}
    +K_{7/3}(x)p_i^{7/3},\qquad
 K_{7/3}(x)=\frac37 C_*^{-4/3}(|x|/h)^{4/3}.
 \tag{CV2}
\]
At \(x=0\) use the zero reserve in (CV2). These two reserves are
alternatives for the same conditional centered variance.

On a receiving panel \(D\) put \(\xi_i=(1-w_i)(f_i-t_i)\ge0\) as
in CPQ15. For \(j=3,7/3\), define
\(P_j=\int_D \xi_i K_j p_i\,d\gamma_2\) and
\(M_j=\int_D \xi_i K_j\,d\gamma_2\). Cauchy–Schwarz for the
mean term and Jensen for the centered variance independently give
\[
 \int_D \frac{\xi_i V_i}{h^4}\,d\gamma_2
 \ \ge\
  \frac{|\int_D \xi_i g_i\,d\gamma_2|^2}
       {h^4\int_D \xi_i p_i\,d\gamma_2}
  +\max_{j=3,7/3}\frac{P_j^{\,j}}{M_j^{\,j-1}} .
 \tag{CV3}
\]
Ratios with zero denominator are zero. Either reserve genuinely adds
to the earlier panel perspective because it bounds the centered
variance. This also applies to the outgoing part of the angular
calibration regret. The same source and receiving label assignments
enter the two terms. The \(P_j\) are weighted versions of the same
positive Mehler row. The cubic perspective \(P^3/M^2\le v\) has the
exact representation \(P^2\le M y,\ y^2\le Pv\) with nonnegative
variables and the closed zero-mass convention. Supporting tangents
give affine lower bounds for either perspective, with directed
brackets for nonrational coefficients.

## Use exact balanced exchanges to sharpen the weighted posterior

Let \(f\) now be an actual ordinary balanced global maximizer with
centered winner prices \(\beta_i\), and set
\(q_{ij}=T_r(f_i-f_j)-\beta_i+\beta_j\).
On \(A_i\) one has \(q_{ij}\ge0\) and
\[
              p_i=\frac13+\beta_i+\frac13\sum_{j\ne i}q_{ij}.
 \tag{CV4}
\]
The established band-wide lower bound \(\beta_i\ge-.06\) gives the
earlier posterior floor \(p_{\min}=41/150\). Its remainder can be
retained by testing exact balanced transfers on incoming labels.

Take either \(K=K_3\) or \(K_{7/3}\) and write
\(w_i=K(1-w_i^{T})1_{A_i\setminus T_i}\), where \(w_i^T\) is the
reference angular weight called \(w_i\) in CPQ5. Put
\(M=\sum_i\int w_i\,d\gamma_2\). For any level \(\lambda>0\), take
ordinary patches \(E_{ij,\lambda}\subset A_i\cap\{w_i\ge\lambda\}\)
that are disjoint among outgoing transfers from each \(i\) and exactly
balanced over labels. Their destinations \(j\) can be any labels. Put
\(D_\lambda=\sum_{i\ne j}1_{E_{ij,\lambda}}(e_j-e_i)\).
The corresponding simultaneous recoloring is ordinary and balanced,
so exact quadratic expansion gives
\[
   \sum_{i\ne j}\int_{E_{ij,\lambda}}q_{ij}\,d\gamma_2
       \ \ge\ \frac12\|T_{\sqrt r}D_\lambda\|_2^2 .
 \tag{CV5}
\]
For example, one can exchange any two opposite wrong-label patches
of equal Gaussian mass, even in unrelated regions of angle and
radius. One may also choose a three-cycle. Whenever the patches at a
level have known split moments, the balanced half-split estimate
(PD1) gives the alternative lower bound
\((\pi r/18)\sum_{i\ne j}\gamma_2(E_{ij,\lambda})^3\) for the left side.

Using (CV4), nonnegative margins of both losing labels, and the layer
representation \(w_i=\int_0^\infty 1_{\{w_i\ge\lambda\}}\,d\lambda\)
up to a null set of levels gives
\[
 \sum_i\int w_i p_i\,d\gamma_2
 \ \ge\
 \sum_i\Bigl(\frac13+\beta_i\Bigr)\int w_i\,d\gamma_2
       +\frac16\int_0^\infty
                    \|T_{\sqrt r}D_\lambda\|_2^2\,d\lambda .
 \tag{CV6}
\]
One can avoid measurability issues by choosing a finite increasing grid
of levels, using one balanced exchange at each upper grid endpoint,
and multiplying its energy by the interval length. Such an exchange
is valid on every level in its interval. The integrand in this
implementation can be replaced by any finite Hermite head norm.
For a single level \(\lambda\), the valid contribution is
\(\frac{\lambda}{6}\|T_{\sqrt r}D_\lambda\|_2^2\).
This charges the first power of the threshold by using the full
ordinary swap. For \(j=3\) or \(7/3\), Jensen over the incoming set gives the
resulting reserve
\[
  \sum_i\int w_i p_i^{\,j}\,d\gamma_2
   \ \ge\ M^{1-j}\left(p_{\min}M+\frac16\int_0^\infty
                      \|T_{\sqrt r}D_\lambda\|_2^2d\lambda\right)^{j},
\]
with zero when \(M=0\). Retain the actual prices from (CV6) if
they are available. For finer localization apply the same proof to
swaps balanced within the chosen receiving region. The tilted row \(\Psi\) in CPQ10 similarly allows an
incoming Jensen bound with \(K=1\). These are the same regret budget.

### A bound in terms of the full transfer norm

The \(K=1\) version gives a quantitative result without selecting
particular trial patches. Write \(E=\|T_{\sqrt r}(t-f)\|_2^2\),
\(L=6r\sqrt3/\pi\), and let \(C=\mathscr C(A,T)\) denote the
incoming angular cost. For \(0\le\lambda\le1\), the Gaussian
mass of wrong sites with cost \(1-w_i^T<\lambda\) is at most
\(\sqrt3\lambda/\pi\). Indeed the angular distance \(\zeta\)
from the nearest boundary ray of the receiving reference label
is then less than \(\pi/6\), and
\[
  1-w_i^T=1-\cos\zeta+\sqrt3\sin\zeta\ge\sqrt3\,\zeta .
\]
There are six one-sided reference strips, each of angular width
at most \(\lambda/\sqrt3\), and their Gaussian mass has no radial
factor.

The full \(f\)-to-\(t\) transfer masses are a nonnegative circulation
on three labels. Decompose it into cycles of length two or three.
After deleting the sites of cost below \(\lambda\), reduce the
coefficients of the cycles containing each over-capacity edge until
that edge fits the remaining capacity. Processing one edge only
reduces the other edge usages. The sum of the coefficient reductions
is at most the sum of the original lost capacities, because the
excess at each processed edge is at most its own lost capacity.
With cycles of length at most three the lost transfer mass is
at most three times the lost capacity sum. Choose an ordinary
subpatch of the remaining eligible set on each edge having that
retained circulation volume. This gives a balanced transfer
\(D_\lambda\) with
\[
  \|(t-f)-D_\lambda\|_2^2\le6\sqrt3\lambda/\pi,\qquad
  \|T_{\sqrt r}((t-f)-D_\lambda)\|_2^2\le L\lambda.
\]
The second inequality uses mean zero for the residual. As
\(E\le r\|t-f\|_2^2\le2r<L\), integrating the lower bound
\((\sqrt E-\sqrt{L\lambda})_+^2\) on the squared gain norm over
\([0,E/L]\) gives \(E^2/(6L)\).
One can apply this pointwise bound directly to the measurable
score-margin integral on each level, without a measurable family
of optimum patches. Equation (CV6) therefore gives
\[
 \sum_i\int_{A_i\setminus T_i}(1-w_i^T)p_i\,d\gamma_2
    \ \ge\ p_{\min}C+\frac{E^2}{36L}.
\]
Putting this into the convex row lower bound (CPQ10) gives
\[
 \frac{\mathcal R}{h^4}
  \ \ge\ C\,\Psi\!\left(p_{\min}+\frac{E^2}{36LC}\right)
  \ \ge\ C\Psi(p_{\min})+\frac{\Psi'(p_{\min})}{36L}E^2 .
 \tag{CV7}
\]
When \(C=0\) the partition equals \(T\) almost everywhere and
the extra term vanishes. The contribution to \(H_{\rm cal}\) in
(CPQ9) beyond the CPQ10 floor is at least
\(\pi r\Psi'(p_{\min})E^2/(432\sqrt3)\).
For a reference fixed by the selected cyclic projection, \(E\ge B\)
by spectral orthogonality. This exchange term can therefore retain
large measured cyclic as well as noncyclic mismatch. It is an
alternative lower bound on the same pair regret as (CV3).

## Numerical replay and scope

The numerical script keeps the same 12 exact polar panels, same
ordinary label assignments and same conditional kernels as the
existing CPQ pilot at \(r=181/200\). It adds the three Gaussian kernel
moments needed for each of the two weights. In each receiving panel
it computes \(P_j\) from the conditional row and \(M_j\) from the
exact angular primitive and radial first or fractional moment. The
evaluation is floating point.

With inner radial mass \(1/2\), the closest tested shape by value
among those satisfying the one-sided slope condition had a deficit
of approximately .0874175 from the simplex. Its CPQ15 mean term was
.157922, the cubic variance added .0251144, the joint maximum added
another .0007922, and the exact full regret term was .582060. Across
the nonzero-regret cases the median retained fraction rose from
.10086 for the mean term alone to .23021 for the sum in (CV3).
With inner radial mass .001 the strongest tested slope-eligible
shape had value deficit about \(1.2331\,10^{-5}\), and its mean term
.000305392 increased to .000308353 against exact .000612768.
The joint maximum does not change this latter case. Thus the
centered reserve is numerically useful on these broader probes but
has little effect on the closest low-radius defects in the pilot.
The cross-angle exchange refinement (CV6) is analytic and was not
used in these numerical tables.

Replay:

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_cpq_polar_panels.py --radial 35 --angular 22 --mass .5
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_cpq_polar_panels.py --radial 35 --angular 22 --mass .001

The numerical shapes are off-contact. A uniform upper bound for
\(H_{\rm cal}\) at actual right contacts remains open.
