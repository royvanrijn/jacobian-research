# Radial mixing from translation stability

Every balanced three-cell Gaussian noise-stability maximizer has
positive angular mixing in each label, at every correlation
\(0<r<1\). The lower bound below depends only on \(r\). It rules out
a neighborhood of every measurable radial set centered at the Gaussian
origin, without prescribing its number or arrangement of annuli.
It also gives matrix constraints on the radial moments of all three
widths together.

Let \(A\) be an actual maximizer and use its two-dimensional active
plane. Put \(f_i=1_{A_i}\), let \(p_i(t)\) be its circular width, and
write \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\). In the centered label plane
\(E=\mathbf1^\perp\), set
\[
a_j=\int p(t)L_j(t)\,d\nu(t),\qquad
\Delta=\frac13 I_3-\int p(t)p(t)^{\mathsf T}\,d\nu(t),\qquad
\delta_i=\Delta_{ii}=\int p_i(1-p_i)\,d\nu .
\]
Here \(L_j\) is the degree \(j\) ordinary Laguerre polynomial, normalized
in \(L^2(\nu)\), and \(C\) is the centroid matrix of
[IB8](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md), with rows
\(-m_i^{\mathsf T}\), \(m_i=\int xf_i\,d\gamma_2\).
Use the scalar bound of IB8 in the form
\[
M_A\preceq (1+b)C^{\mathsf T}C,\qquad
b=\frac{1-r\kappa}{r(1-r)\kappa}>0.
\]
Every actual balanced maximizer admits
\(\kappa=\kappa_1=p_*\sqrt{1-r^2}/(r\sqrt{2/\pi})\),
where \(p_*=\phi(\Phi^{-1}(1/3))\).
At a rightmost contact, one can take
\(\kappa=\max(\kappa_1,\kappa_2)\) with
\(\kappa_2=3p_*^2/(2r S'_r(T))\). This latter choice uses the
right-contact derivative inequality. All numerical bounds below
use \(\kappa_1\) and therefore apply to arbitrary actual maximizers.

## One radial moment matrix for all labels

For \(\Lambda>0\) define
\[
\begin{aligned}
q_{j\ell}
  &=4^{-j}\binom{2\ell}{\ell}
             \binom{2j-2\ell}{j-\ell},\qquad 0\le \ell\le j,\\
g_j(r,\Lambda)
  &=\left(\sum_{\ell=0}^j
          \frac{q_{j\ell}}{\Lambda+2\ell r^{2j-1}}\right)^{-1}
       -\Lambda,\qquad
Z_\Lambda=\sum_{j\ge1} g_j(r,\Lambda)a_j a_j^{\mathsf T}.
\end{aligned}
\]
Every coefficient \(g_j\) is positive. For a self-adjoint matrix \(D\),
write \(D_+\) for its positive part. An actual maximizer satisfies
\[
 \operatorname{tr}_E
 \left[Z_\Lambda-\Lambda(\Delta-CC^{\mathsf T})\right]_+
 \le b\,\lambda_{\min}(C^{\mathsf T}C).                         \tag{RI1}
\]
This test also holds for any finite truncation of \(Z_\Lambda\).

To prove the inequality, fix a unit spatial direction \(n\), and use
the normalized product Hermites in the coordinates \(n,n^\perp\).
On degree \(2j\), the radial unit vector \(L_j(t)\) has nonzero
coordinates only at even degrees \(2\ell\) in the \(n\) coordinate.
Their squared values are \(q_{j\ell}\). This follows by the Laguerre
addition formula with the two parameters \(-1/2\), and the
identity between \(L_\ell^{-1/2}(x^2/2)\) and the even Hermite
polynomial. The two identities follow by multiplying their
generating series. In particular \(\sum_\ell q_{j\ell}=1\) and
\(\sum_\ell 2\ell q_{j\ell}=j\) by symmetry.

For a real linear combination \(F=\sum_i\eta_i f_i\) and its
degree \(2j\) part \(F_{2j}\), apply Cauchy–Schwarz to its inner
product with \(L_j\), weighting an \(n\)-degree \(m\) coordinate
by \(\Lambda+m r^{2j-1}\). This yields
\[
 g_j(r,\Lambda)|\eta^{\mathsf T}a_j|^2
 \le r^{2j-1}\|\partial_n F_{2j}\|_2^2
      +\Lambda\big(\|F_{2j}\|_2^2-|\eta^{\mathsf T}a_j|^2\big).
                                                               \tag{RI2}
\]
The right-hand expression is formed from the derivative and residual
of the same partition. The Gram matrix of
\(f_i-p_i\) over labels is exactly \(\Delta\), since the indicator
Gram is \(I_3/3\) and radial projection is orthogonal. Its degree-one
Gram is \(CC^{\mathsf T}\). Summing (RI2) over even degrees and
enlarging the nonradial remainder to all degrees above one gives
\[
 Z_\Lambda-\Lambda(\Delta-CC^{\mathsf T})
 \preceq
 \left(
  \sum_{m\ge2} r^{m-1}
    \left\langle \partial_n \Pi_m f_i,\partial_n\Pi_m f_j\right\rangle
 \right)_{ij}.
\]
The matrix on the right is positive semidefinite, has label sum
zero, and has trace \(n^{\mathsf T}(M_A-C^{\mathsf T}C)n\).
Taking the trace on the positive eigenspace of the left matrix
bounds its positive-part trace by this quantity. By IB8 the
trace is at most \(b|Cn|^2\), and minimizing over \(n\) proves
(RI1). The argument with finite heads follows from the same
nonnegative bounds. The infinite series converges since
\(g_j\le j r^{2j-1}\) by the weighted arithmetic–harmonic mean
inequality.

### Constraints using widths alone

Let \(V_\Lambda=Z_\Lambda-\Lambda\Delta\) and put
\(s=\lambda_{\min}(C^{\mathsf T}C)\). The full rank from
[the translation test](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-active-dimension-is-impossible)
gives \(CC^{\mathsf T}\succeq sI_E\) on \(E\).
Evaluating the largest eigenvalue and trace in (RI1) therefore gives
\[
 \lambda_{\max,E}(V_\Lambda)\le (b-\Lambda)s,\qquad
 \operatorname{tr}_E V_\Lambda\le (b-2\Lambda)s.
\]
In particular
\[
 Z_b\preceq b\Delta,\qquad
 \operatorname{tr}_E Z_{b/2}\le\frac b2\operatorname{tr}_E\Delta. \tag{RI3}
\]
For \(b/2\le\Lambda\le b\) the same two lines give
\[
 (2\Lambda-b)\lambda_{\max,E}(V_\Lambda)
       +(b-\Lambda)\operatorname{tr}_E V_\Lambda\le0.            \tag{RI4}
\]
All three statements remain valid with finite \(Z_\Lambda\).
For a fixed label probe \(\eta\in E\), each directional
test from \(Z_b\preceq b\Delta\) is the convex quadratic inequality
\[
 b\int |\eta^{\mathsf T}p|^2\,d\nu+
       \sum_jg_j(r,b)|\eta^{\mathsf T}a_j|^2
 \le \frac b3|\eta|^2.
\]
Thus a radial optimization can enforce these conditions while
retaining the common three-label radial profile. These are
necessary conditions for the widths of actual maximizers. They
do not assume that every aligned-arc profile comes from one.

## Explicit single-label mixing bound

The following scalar bound uses only \(r\), \(\delta_i\), and the
optional additional centroid or even-degree data of label \(i\).
Put
\[
 R_i=S_r(p_i)-1/9,\qquad
 \delta_{i,\mathrm{even}}=
      \sum_{j\ge1}\left(\|\Pi_{2j}f_i\|_2^2-|a_{j,i}|^2\right).
\]
Here \(S_r(p_i)\) is the one-label noise stability of the radial
function \(p_i(|x|^2/2)\).
The chord bound on the convex function
\(m\mapsto(\Lambda+m r^{2j-1})^{-1}\) over \(0\le m\le 2j\),
with mean \(j\) under \(q_{j\ell}\), gives
\[
 g_j(r,\Lambda)\ge \frac{\Lambda j r^{2j-1}}
                              {\Lambda+j r^{2j-1}}
             \ge \frac{\Lambda}{r(\Lambda+r)}r^{2j}.
\]
In (RI2) take \(F=f_i\) and a unit vector
\(n\perp(m_j-m_k)\), where \(j,k\) are the other two labels.
Then \(|Cn|^2=3|m_i\cdot n|^2/2\).
At each degree, the sum of the three directional derivative
functions vanishes. The squared norm of any one is at most
two-thirds of their summed squared norms, by Cauchy–Schwarz
on the other two. Thus the even derivative energy of label \(i\)
is at most \(b|m_i\cdot n|^2\), by IB8 after removing the
degree-one term. Summing (RI2) and minimizing over \(\Lambda>0\)
gives
\[
 R_i\le r\left(\sqrt b\,|m_i\cdot n|
                  +\sqrt{r\,\delta_{i,\mathrm{even}}}\right)^2. \tag{RI5}
\]
Indeed, for each price the upper bound is
\(r(1+r/\Lambda)
 (b|m_i\cdot n|^2+\Lambda\delta_{i,\mathrm{even}})\),
whose infimum is the displayed square. The same infimum
formula covers zero terms by limits.

For a bound independent of the centroid, the largest first
angular coefficient at width \(p_i(t)\) is
\(\sin(\pi p_i(t))/\pi\), obtained by a centered arc.
Also \(\sin(\pi p)\le4p(1-p)\) on \([0,1]\). To see this,
\((1-\cos y)/y^2\) decreases on \([0,\pi/2]\) and its endpoint value
is \(4/\pi^2\), so use \(y=\pi(p-1/2)\).
Writing \(q(t)=p_i(t)(1-p_i(t))\), we obtain
\[
 |m_i|\le \frac{4\sqrt2}{\pi}\int \sqrt t\,q(t)\,d\nu(t).
\]
Since \(0\le q\le 1/4\) and \(\int q\,d\nu=\delta_i\),
\(\int t q\,d\nu\le \delta_i(1+\log(1/(4\delta_i)))\).
For this inequality, move the mass of \(q\) to the largest
radii by comparing with \(q^*=\frac14 1_{\{t\ge\log(1/(4\delta_i))\}}\).
Subtracting the common threshold times the mass shows the
inequality pointwise and integrating yields the claimed value.
Cauchy–Schwarz then gives
\[
 |m_i|^2\le
 \chi(\delta_i):=
 \min\left(\delta_i,\frac{32}{\pi^2}\delta_i^2
              \left(1+\log\frac1{4\delta_i}\right)\right).
                                                               \tag{RI6}
\]
The first alternative is the degree-one part of the nonradial
norm. We use \(\chi(0)=0\).

Write \(S_r(H)\) for the one-label stability of a Gaussian
halfspace of measure \(1/3\), and define
\[
 d(r)=S_r(T)-2S_r(H)-1/9.
\]
By actual maximality and the scalar Gaussian noise-stability
inequality, \(S_r(f_i)-1/9\ge d(r)\). The nonradial contribution
to \(S_r(f_i)-1/9\) is at most \(r\delta_i\).
Combining the last two displays yields a simple monotone bound
\[
 d(r)\le r\delta_i+
     r\left(\sqrt{b\,\chi(\delta_i)}+\sqrt{r\,\delta_i}\right)^2.
                                                               \tag{RI7}
\]
A sharper closed scalar alternative retains
\(x=|m_i|^2\) and uses
\(\delta_{i,\mathrm{even}}\le\delta_i-x\). The nonradial
contribution is at most \(r x+r^2(\delta_i-x)\). Therefore in
place of the right side of (RI7) one may use
\[
 r\max_{0\le x\le\chi(\delta_i)}
       \left[2r\delta_i+(1+b-2r)x+
                     2\sqrt{brx(\delta_i-x)}\right].
\]
The maximizing \(x\) is
\(\min\{\chi(\delta_i),\,
\delta_i(1+\frac{1+b-2r}{\sqrt{(1+b-2r)^2+4br}})/2\}\).

### Positive bound at every correlation

For \(q_*=\Phi^{-1}(1/3)\), differentiating the bivariate Gaussian
density with respect to correlation is the same as applying
its mixed spatial derivative. Integrating over the halfspace
pair gives
\[
 (S_r(H))'=\frac{e^{-q_*^2/(1+r)}}{2\pi\sqrt{1-r^2}}.
\]
The exact three-sector stability is
\[
 S_r(T)=\frac13+
 \frac{3}{4\pi^2}
       \big(\arccos(-r)^2-\arccos(r/2)^2\big).
\]
Its derivative is strictly larger than \(1/(\pi\sqrt{1-r^2})\).
For \(r\ge1/2\), the term containing \(\arccos(-r)\) alone is
at least that large. For \(0\le r\le1/2\), the corresponding
quantity in square brackets after factoring \(3/(2\pi^2\sqrt{1-r^2})\)
is
\[
 \arccos(-r)+\frac{\sqrt{1-r^2}}{2\sqrt{1-r^2/4}}\arccos(r/2)
 > \frac\pi2+\frac{\sqrt3}{4}\frac{5\pi}{12}>\frac{2\pi}{3},
\]
using \(\cos(5\pi/12)>1/4\).
Thus \(d(r)>0\) for \(r>0\) and (RI7) yields a positive
lower bound on every \(\delta_i\). For any centered measurable
radial set \(B\),
\[
 \|1_{A_i}-1_B\|_{L^1(\gamma_2)}
   \ge\int\min(p_i,1-p_i)\,d\nu\ge\delta_i .
\]

### Uniform explicit bounds

To verify the table, use \(2/5<|q_*|<11/25\). Then
\[
 d(r)\ge S_r(T)-\frac13
             -\frac{e^{-2/25}}{\pi}\arcsin(r),
 \qquad
 b\le \frac{2e^{(11/25)^2/2}/\sqrt{1-r^2}-r}{1-r}-1.
\]
The lower bound increases in \(r\) by the derivative comparison
above. The upper bound increases by differentiation, since
\(2 e^{(11/25)^2/2}>1\). The term
\(\delta^2(1+\log(1/(4\delta)))\) increases on
\(0\le\delta\le2/9\). The checker evaluates the lower bound on
\(d\) at the left endpoint and bounds the right side of (RI7)
at the upper endpoint and the proposed impurity. No interval
discretization or maximizer geometry beyond IB8 is used in
these endpoint comparisons.

| Correlations | Strict lower bound on each \(\delta_i\) |
| --- | ---: |
| \([.75,.85]\) | .012 |
| \([.85,.88]\) | .0115 |
| \([.88,.90]\) | .0108 |
| \([.88,.95]\) | .0063 |
| \(\{.95\}\) | .0072 |
| \([.95,.98]\) | .0035 |
| \([.98,.99]\) | .0022 |

## Convex per-label stability tests

For each label, the same inequality \(S_r(f_i)-1/9\ge d(r)\)
and the radial/nonradial splitting give the additional necessary
condition \(R_i+r\delta_i\ge d(r)\). Equivalently, writing
\(z_i=p_i-1/3\) and \(K_0\) for the radial OU operator,
\[
 \left\langle z_i,(rI-K_0)z_i\right\rangle_\nu
 \le \frac{2r}{9}-d(r).                                        \tag{RI8}
\]
This is a convex quadratic constraint on the balanced radial
profile, since \(K_0\) has eigenvalues \(r^{2j}\), \(j\ge1\),
on its mean-zero subspace. A finite necessary test is
\[
  (r-r^{2N+2})\int z_i^2\,d\nu
       -\sum_{j=1}^N(r^{2j}-r^{2N+2})|a_{j,i}|^2
       \le \frac{2r}{9}-d(r).
\]
Its left side is again a positive quadratic form, by Parseval.
The omitted operator is positive. Both tests retain the same
radial moments and width norm as (RI3), and they apply
separately to each label.

For per-label prices \(\mu_i\ge0\), adding \(\mu_i\) times the slack
in (RI8) gives a valid upper bound on the objective of a
candidate maximizer. In expanding this term, retain
\(-\mu_i r(1-r)\int z_i^2\,d\nu\) exactly. The remainder
\(-\mu_i\langle z_i,(r^2I-K_0)z_i\rangle_\nu\) is concave on
mean-zero profiles, so its tangent at any chosen balanced
reference gives a separable linear pressure.
For a stronger nonlinear constraint, the exact aligned-arc
stability of the single label must also be at least
\(1/9+d(r)\) by circular rearrangement.

At rate \(.95\), the directed check gives \(d(.95)>.16563\).
Use \(|q_*|>.4307\) and substitute
\(r=\sin\theta\) into the halfspace derivative integral.
The resulting integrand is increasing, so the upper Riemann sum
on 256 equal angular intervals gives the stated bound.

## Matched numerical test at rate .95

A fixed homogeneous tangent of the sharp aligned-pair Gram
comparison was tested on 48 equal-\(\nu\)-mass panels, with a
fixed bank of cold and warm starts. The control imposed (RI3)
through 48 Laguerre degrees and 19 directions in the label plane,
the \(.0072\) individual floors, and the certified \(.026\)
total-mixing floor. Adding only (RI8), using the conservatively
rounded threshold \(d(.95)\ge .1498\) in the search, gave the
following floating-point comparison.

| Model | Largest compressed gain found | Aligned gain of that profile |
| --- | ---: | ---: |
| Control | .020232 | −.264940 |
| With convex individual stability cuts | .000136 | −.007733 |
| With individual aligned stability cuts | approximately zero | approximately zero |

The convex-cut survivor has aligned individual excesses
approximately \((.17545,.17545,.15945)\). The last falls below the
directed threshold \(d(.95)>.16563\). The optional third run replaces
the convex individual cut by the individual aligned cut at threshold
\(.16563\), keeping the reference and the same 38 starts. It found
no positive compressed value among its numerically admissible
outputs. The constant profile is feasible and gives zero, so a
strict uniform negative margin is unavailable on the whole class.
This finite-panel optimization is numerical evidence of which
constraint removes the earlier adverse profiles. It supplies
neither a continuous radial certificate nor a new interval of
global optimality.

[Matched numerical replay](explore_three_cell_radial_flux_prices.py) ·
[Fixed shape and warm starts](three_cell_radial_flux_95_numerical.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/explore_three_cell_radial_flux_prices.py --exact-aligned

[Directed endpoint checker](check_three_cell_radial_flux_impurity.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_flux_impurity.py
