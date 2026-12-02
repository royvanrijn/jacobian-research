# Fractional exterior phases and Gaussian energy along translations

Fix a positive correlation \(0<r<1\). Along each exact outward
dilation orbit, translating a stationary Gaussian winner partition
gives an exact iteration of one fixed Gaussian assignment rule.
Its adjusted stability is monotone on physical-size windows, with
Gaussian rather than compact localization. This excludes constant
fractional limits supported on all labels.

For an actual planar three-cell maximizer, let \(m(z)\) be the
discrete exterior equilibrium. If it mixes labels \(i,j\) and
omits \(k\), the point \(z\) lies in an open scale-invariant
region where the omitted label stays a macroscopic distance
away along its orbit. That distance, divided by the orbit radius,
cannot exceed \(\sqrt{1-r}\) in the limit. In particular, one
bounded cell forces the exterior equilibrium of the entire
partition to be ordinary almost everywhere, at every positive
correlation.

## Monotonicity on physical-size Gaussian windows

Write \(f_\ell=1_{A_\ell}\), where \(f\) is any ordinary
stationary Gaussian winner partition with fixed prices
\(\beta_\ell\). Let \(T_r\) be the Ornstein–Uhlenbeck noise
operator for standard Gaussian measure \(\gamma_d\). Fix
\(z\ne0\) and write \(q_n=r^{-n}z\),
\(a_n(u)=f(q_n+u)\). The adjusted winning score at
\(q_{n+1}+u\) is exactly
\[
  T_r f(q_{n+1}+u)-\beta=T_r a_n(u)-\beta ,
\]
because \(r q_{n+1}=q_n\). Thus \(a_{n+1}\) maximizes the
pointwise linear score with coefficient \(T_r a_n-\beta\).
On \(L^2(\gamma_d)\) write
\[
 F(b)=\langle b,T_r b\rangle-2\int\beta\cdot b\,d\gamma_d,
 \qquad
 \|b\|_r^2=\langle b,T_r b\rangle .
\]
Self-adjointness gives
\[
 F(a_{n+1})-F(a_n)=
     \|a_{n+1}-a_n\|_r^2
       +2\int(a_{n+1}-a_n)\cdot(T_r a_n-\beta)\,d\gamma_d
     \ \ge\ 0 .                                               \tag{TG1}
\]
Both summands are nonnegative and their sums over \(n\) are
finite, since \(F\) is bounded on partitions. No translated
mass constraint is used.
[Exact stationary score rule for actual maximizers](MAXIMIZER_PERTURBATIVE_RIGIDITY.md#assignment-and-the-exact-information-supplied-by-global-maximality)

For almost every \(z\), the physical translates \(a_n\)
converge locally weak-* to a constant probability vector
\(p=m(z)\), with the adjusted scores \(p_\ell-\beta_\ell\)
equal to their maximum \(\lambda\) on the positive coordinates
of \(p\). Gaussian tails upgrade this convergence to weak
\(L^2(\gamma_d)\). The Hermite eigenvalues of \(T_{\sqrt r}\)
are positive and tend to zero by degree, each degree having
finite multiplicity. Hence \(\|a_n-p\|_r\to0\) and
\(F(a_n)\to F(p)\).
[Discrete exterior equilibrium, OT1](GAUSSIAN_OUTWARD_THRESHOLD_LIMIT.md#a-unique-equilibrium-on-almost-every-orbit)

If every adjusted score at \(p\) equals \(\lambda\), then
\[
 F(a_n)-F(p)=\|a_n-p\|_r^2>0
\]
for a fractional \(p\). The linear term in the expansion
vanishes because the coordinates of \(a_n-p\) sum to zero,
and strict positivity follows from the Hermite eigenvalues
and the fact that \(a_n\) is ordinary. This contradicts
(TG1) and \(F(a_n)\to F(p)\). In particular, a constant
fractional equilibrium with full support cannot arise as
the limit of the physical translates of a stationary
Gaussian winner.

## A pair energy controlled by the future omitted label

Now let \(A\) be an actual planar three-cell maximizer with
positive prescribed masses. Suppose the equilibrium at \(z\)
is fractional with support \(\{i,j\}\), and write \(k\) for
the omitted label. Put
\[
 b_n=a_{n,i}-a_{n,j},\qquad
 c=\beta_i-\beta_j=p_i-p_j,\qquad
 e_n=\|b_n-c\|_r .
\]
The centered pair score at step \(n+1\) is \(T_r(b_n-c)\).
Where \(a_{n+1,k}=0\), the new contrast \(b_{n+1}\) is a
maximizing sign for that score. It therefore improves the
linear objective over the old contrast \(b_n\), even if
\(b_n=0\). Where \(a_{n+1,k}=1\), the linear loss is at most
\(|T_r(b_n-c)|\) pointwise. Expanding the pair energy gives
\[
 e_{n+1}^2\ge e_n^2
       -2\int a_{n+1,k}|T_r(b_n-c)|\,d\gamma_2
 \ge e_n^2-2 e_n\,\|a_{n+1,k}\|_r .                           \tag{TG2}
\]
For the last inequality write the integral as the pairing of
\(T_{\sqrt r}(b_n-c)\) with \(T_{\sqrt r}(a_{n+1,k}s_n)\),
where \(s_n=\operatorname{sgn}(T_r(b_n-c))\). The positive
Mehler kernel gives
\(\|a_{n+1,k}s_n\|_r\le \|a_{n+1,k}\|_r\).
Rearranging the quadratic bound gives
\(e_n\le e_{n+1}+2\|a_{n+1,k}\|_r\). Since \(e_n\to0\) by
compactness of \(T_{\sqrt r}\), it follows that
\[
                 e_n\le 2\sum_{j>n}\|a_{j,k}\|_r .             \tag{TG3}
\]
The loss is charged to the **next** omitted-label set.
A point that leaves the omitted label incurs no loss in the
pair energy.

Let \(O_k\) be the open strict-winner set of label \(k\), and
\(D_j=\operatorname{dist}(q_j,O_k)\). Up to a null set, the
function \(a_{j,k}\) vanishes in \(B_{D_j}(0)\). The joint
Lebesgue density of the two \(r\)-correlated standard planar
Gaussians is bounded above by
\[
 (2\pi)^{-2}(1-r^2)^{-1}
 \exp\!\left(-\frac{|x|^2+|y|^2}{2(1+r)}\right).
\]
Integrating for \(|x|,|y|\ge D_j\) gives
\[
                 \|a_{j,k}\|_r
                 \le C_r \exp\!\left(-\frac{D_j^2}{2(1+r)}\right).
                                                               \tag{TG4}
\]
If \(\liminf_{j\to\infty}D_j/|q_j|>\sqrt{1-r}\), choose
\(u_0>\sqrt{1-r}\) strictly below that liminf. The radii
\(|q_j|=r^{-j}|z|\) grow geometrically, so (TG3)–(TG4) give,
for all sufficiently large \(n\),
\[
      e_n\le C_{r,z,u_0}
             \exp\!\left(-\frac{u_0^2 |q_{n+1}|^2}{2(1+r)}\right).
                                                               \tag{TG5}
\]
Indeed, after the first term the ratios in the exponential
sum go to zero uniformly as \(n\) grows.

## The interface test

On \(B_1(q_{n+1})\) the adjusted pair contrast is the translated
\(T_r(b_n-c)\). The derivatives in the first variable of the
\(T_{\sqrt r}\) Mehler kernel have uniformly bounded
\(L^2(\gamma_2)\) norm for observation points in \(B_1(0)\).
This follows directly from the Gaussian kernel formula,
since the derivative is a linear polynomial times the kernel.
The factorization \(T_r=T_{\sqrt r}T_{\sqrt r}\) and
Cauchy–Schwarz therefore bound the gradient on
\(B_1(q_{n+1})\) by \(C_r e_n\).

For an actual maximizer, set \(\kappa=(1-r)/(2(1+r))\).
On a regular \(i,j\) interface the critical measure is
\((2\pi)^{-1}e^{-\kappa |x|^2}d\mathcal H^1/a_{ij}(x)\),
where \(a_{ij}\) is the magnitude of the adjusted pair
gradient. This measure has bounded mass in all unit balls
by the first extra-coordinate stability inequality and the
positive same-pair Mehler kernel.
[Critical reciprocal-gradient measure, EI2–EI3](THREE_CELL_EXTERIOR_INDEX_AND_DILATION_CHAIN.md#the-critical-measure-for-compactness)

Consequently the length of the \(i,j\) interface in
\(B_1(q_{n+1})\) is at most
\[
 C_r e_n \exp\bigl(\kappa(|q_{n+1}|+1)^2\bigr) .
\]
This tends to zero by (TG5), since \(u_0^2>1-r\). But the
physical weak-* limit puts both incident labels in this ball
with volume fractions tending to \(p_i,p_j\in(0,1)\), and
\(k\) is absent for large \(n\). Relative isoperimetry of the
unit ball gives a positive lower bound for their interface
length, a contradiction. Here the interface length equals
the interior perimeter of each label in the two-label ball.
[Actual interface regularity, G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

We have shown that every fractional two-label equilibrium
of an actual planar three-cell maximizer satisfies
\[
       \liminf_{j\to\infty}
       \frac{\operatorname{dist}(q_j,O_k)}{|q_j|}
                            \le \sqrt{1-r}.                    \tag{TG6}
\]
If any cell is bounded, it is omitted from every such
exterior limit, and this ratio tends to \(1\). Thus (TG6)
excludes all two-label fractional equilibria in that case.
Three-label fractional equilibria are excluded by (TG1),
so the exterior limit is ordinary almost everywhere.

## The asymptotic omission distance

Center the prices so that \(\sum_\ell\beta_\ell=0\).
For an actual three-cell maximizer,
\(\theta_k=1/3+\beta_k>0\), and any adjusted-score win by
\(k\) requires \(T_r f_k\ge\theta_k\).
[Positive winning score, PP1](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#a-positive-own-label-score-on-its-winning-set)

Write \(D(x)=\operatorname{dist}(x,O_k)\) and choose
\(C_0>0\) with
\(\Pr(|\sqrt{1-r^2}Z|>C_0)<\theta_k\), for
\(Z\sim\gamma_2\). If \(D(x)>C_0\), any conditional mean
within distance \(D(x)-C_0\) of \(x\) assigns \(O_k\)
probability below \(\theta_k\), so \(k\) loses strictly.
Thus
\[
             D(x/r)\ge r^{-1}(D(x)-C_0)_+ .                    \tag{TG7}
\]
The functions \(r^nD(r^{-n}z)-C_0r^n/(1-r)\) are
nondecreasing in \(n\), by (TG7), and the distance functions
are 1-Lipschitz after scaling. Fixing a point of \(O_k\)
bounds the scaled distances on compact sets. Hence
\(r^nD(r^{-n}z)\) converges locally uniformly to a
1-Lipschitz function \(d_\infty(z)\).
Set \(E_k=\{z:d_\infty(z)>0\}\). It is open and invariant
under dilation by \(r\). In fact
\[
                 d_\infty(z)=\operatorname{dist}(z,E_k^c).
                                                               \tag{TG8}
\]
The Lipschitz bound gives the inequality from above. If a
closed ball about \(z\) belongs to \(E_k\), then local
uniform convergence makes it disjoint from \(r^n O_k\)
for all sufficiently large \(n\). Its radius is a lower
bound for the rescaled distances at \(z\), which gives the
reverse inequality. This is the distance argument used for
pure winning regions, here applied to the absence of one
label.
[Pure-phase distance argument, OT10](GAUSSIAN_OUTWARD_THRESHOLD_LIMIT.md#exact-interior-distances-and-bounded-thick-components)

At every phase \(z\) where the physical equilibrium exists,
\(m_k(z)=0\) if and only if \(z\in E_k\). One implication
follows from the absence of that label throughout every fixed
physical window for large \(n\). Conversely, an omitted
label at a two-label equilibrium has adjusted score gap
\(3\theta_k/2>0\). At a pure equilibrium its gap is also
strict, since \(\beta_i-\beta_k<1\) for positive-mass labels.
The smoothed physical windows converge locally uniformly
to the equilibrium scores by Gaussian smoothing. Thus
\(D(r^{-n}z)\) exceeds any fixed radius for large \(n\).
Once this radius exceeds \(C_0/(1-r)\), (TG7) implies
\(d_\infty(z)>0\).
Every fractional exterior phase omitting \(k\) therefore
lies at a positive distance from \(E_k^c\), but that
distance is at most \(\sqrt{1-r}|z|\), by (TG6) and (TG8).

## Entry into the omitted cell

The loss in (TG2) is supported more precisely on
\[
    I_j=\{u:a_{j,k}(u)=1,\ a_{j-1,k}(u)=0\}.
\]
At a point that stays in \(k\), both signed pair labels
are zero and the linear change is zero. Thus every
occurrence of \(a_{j,k}\) in (TG2)–(TG3) can be replaced by
\(1_{I_j}\). In original coordinates centered at \(q_j\),
entry means that \(x=q_j+u\) belongs to cell \(k\) while
\(x-(1-r)q_j\) does not. With distance measured to the
essential support and empty-set distance taken as infinity,
the same joint tail bound and interface test now give
\[
          \liminf_{j\to\infty}
             \frac{\operatorname{ess\,dist}(0,I_j)}{|q_j|}
                          \le\sqrt{1-r}                       \tag{TG9}
\]
at every two-label fractional phase. Local absence of \(k\)
used in the interface test follows from (TG7)–(TG8),
independently of the entering sets.

In particular, if the omitted-cell indicators of the
translated windows are eventually nonincreasing pointwise
almost everywhere, pair energy is eventually nondecreasing.
Its limit is zero, which forces \(b_n=c\) almost everywhere
for a finite \(n\), by strict positivity of \(T_r\).
A probability vector with two positive coordinates has
\(|c|<1\). If \(c\ne0\) this is incompatible with
\(b_n\in\{-1,0,1\}\). For \(c=0\) it would mean that the
whole translated partition has label \(k\) almost everywhere,
contrary to the positive masses of \(i,j\). Thus there is no
fractional phase on such an orbit. The monotonicity condition
holds, for example, if translating the omitted cell by any
nonnegative multiple of \(-z\) keeps it inside itself up to
null sets, since \(q_j-q_{j-1}\) is a positive multiple of
\(z\).

## An energy floor from the balanced central partition

For \(q\in\mathbb R^2\), write \(a_q(u)=f(q+u)\) and
\(G(q)=F(a_q)\). The exact winner rule applies as in
(TG1) from \(rq\) to \(q\). In particular
\[
 G(q)-G(rq)\ge\|a_q-a_{rq}\|_r^2
      \ge |M(q)-M(rq)|^2,\qquad
 M(q)=\int a_q\,d\gamma_2 .                                   \tag{TG10}
\]
The last inequality keeps just the constant Hermite mode.
The derivative of \(M\) at zero has rows
\(\int x f_\ell(x)\,d\gamma_2(x)\), by differentiating the
shifted Gaussian density. These centroid vectors span the
active plane for an actual balanced three-cell maximizer.
Thus for all sufficiently small \(q\),
\(|M(q)-M(rq)|\ge c|q|\) with \(c>0\) depending on \(r,A\).
Indeed the derivative difference is \(1-r\) times the
centroid map, whose least singular value is positive, and
the Gaussian second derivatives bound the quadratic
Taylor error uniformly. The same constants work for
actual maximizers on a compact positive-correlation band:
their strong compactness and full centroid rank give a
uniform positive lower singular value, and \(r\) stays
bounded away from one.
[Full planar centroid rank](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-active-dimension-is-impossible)
[Uniform rank on compact bands](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#a-uniform-gap-from-conical-geometry)

Continuity of translated Gaussian integrals and iteration
toward zero show \(G(q)\ge G(0)\). Keeping the small
increment in (TG10), or contracting a larger \(q\) until
its radius lies in a fixed positive interval inside the
small-radius range, gives
\[
              G(q)\ge G(0)+c_1\min\{|q|^2,1\}                \tag{TG11}
\]
with \(c_1>0\), uniform on compact correlation bands as
above. For centered prices and balanced cells,
\(G(0)=S_r(A)\). Therefore every physical equilibrium \(p\)
at a nonzero phase satisfies \(F(p)\ge S_r(A)+c_1\),
by applying (TG11) along the outward orbit and taking the
limit.

Write \(s=S_r(A)\). A pure equilibrium supported on \(k\)
has \(F(p)=1-2\beta_k\). A fractional equilibrium supported
on \(i,j\) and omitting \(k\) has
\(p_i-p_j=\beta_i-\beta_j\) and \(p_i+p_j=1\), giving
\[
        F(p)=\frac12+\beta_k-\frac12(\beta_i-\beta_j)^2 .
\]
In particular the corresponding necessary price bounds are
\[
 \begin{array}{ll}
 p=e_k:\!\! &\displaystyle\quad
             \beta_k\le\frac{1-s-c_1}{2},\\[1ex]
 \operatorname{supp}p=\{i,j\}:\!\! &\displaystyle\quad
             \beta_k\ge s-\frac12+c_1
                                +\frac12(\beta_i-\beta_j)^2 .
 \end{array}                                                   \tag{TG12}
\]
Thus a label with some pure phase cannot also be omitted
from a fractional phase when \(s\ge2/3\).
At \(s\ge2/3\), any omitted label of a fractional phase has
\(\beta_k>1/6\). There is at most one such label, since the
prices sum to zero and every price is greater than
\(-1/3\). It cannot have a pure phase, by the first bound.
Consequently if fractional phases occur in this stability
range, all of them omit the same label \(k\), and
\(m_k=0\) almost everywhere globally.

When all prices vanish and \(s\ge1/2\), (TG12) excludes all
two-label fractional phases. Together with (TG1), this
forces the discrete exterior limit to be ordinary almost
everywhere. In particular it applies to zero-price actual
balanced maximizers for \(r\ge4\pi/27\). The centered
regular simplex is an admissible competitor, and its
first two total squared Hermite weights are \(1/3\) and
\(9/(8\pi)\), by integration over its three sectors.
All remaining terms in its stability at positive correlation
are nonnegative, so \(s\ge1/3+9r/(8\pi)\ge1/2\) in this
range.
