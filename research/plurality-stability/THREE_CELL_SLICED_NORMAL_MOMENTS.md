# Finite Gaussian interface exclusion from shared sliced normal moments

Let \(A\) be an actual ordinary balanced planar Gaussian noise
stability maximizer. In orthonormal coordinates \((s,u)\) about the
Gaussian origin, fix a label \(k\). For each \(s\) in some measurable
bounded observation set \(E\), retain any collection of complete
intervals of label \(k\) on the normal fiber. The interval endpoints
must be actual regular transverse interfaces, and must lie in
\([-U,U]\) for a fixed \(U<\infty\). Their adjoining labels may switch
arbitrarily. Assume that the retained intervals have positive length
\(\ell(s)\), and let \(m(s),V(s)\) be the mean and variance of the
uniform Lebesgue law on their union. For an interval \(J\) give its two
endpoints weights \(p_J(s)=|J|/\ell(s)\), and put
\[
  \Theta(s)=\sum_J p_J(s)^2,\quad
  \sigma^2=1-r^2,\quad \beta=\frac{1-r}{2(1+r)}.
\]

For any nonnegative tangent weight \(g\) supported on \(E\), put
\(Z=\langle g,T_rg\rangle_{L^2(\gamma_1)}\) and define \(\mathbb E_g\)
using the normalized tangent pair law
\(Z^{-1}g(s)g(t)\pi_r^{(1)}(s,t)\,ds\,dt\).
Then
\[
 \frac32\,Z
  \exp\left[-\frac{2r}{3\sigma^2}
       \mathbb E_g\big((m(s)-m(t))^2+3V(s)+3V(t)\big)\right]
  \ \le e^{\beta U^2}\int g(s)^2\Theta(s)\,d\gamma_1(s).      \tag{FM8}
\]
The right side can be enlarged by replacing \(\Theta\) by one.
Neither a Lipschitz graph nor a uniform small width is assumed.
The norm estimate strictly improves if the retained length is
fragmented between many short intervals.

## Endpoint law and the positive Gaussian form

Work on almost every regular transverse fiber. The coarea formula
gives measurable endpoint data and permits discarding the null
set of singular, tangential or multiple endpoints. On a given
fiber, choose a retained interval \(J\) with probability \(p_J\)
and then choose one of its endpoints uniformly. Denote the endpoint
coordinate by \(X_s\) and its tag by \(d_s\). Both tags can be
oriented towards \(k\), so their pairings are either one or two.
The conditional endpoint mean is \(m(s)\), because each interval's
mean is its midpoint. If \(D_J=|J|/2\) and \(c_J\) is its midpoint,
\[
 \begin{split}
 \operatorname{Var}(X_s\mid s)
       &=\operatorname{Var}_{p_J}(c_J)+\mathbb E_{p_J}D_J^2,\\
 V(s)&=\operatorname{Var}_{p_J}(c_J)+\tfrac13\mathbb E_{p_J}D_J^2 .
 \end{split}
\]
Thus the endpoint variance is at most \(3V(s)\), with no penalty
from placing the distinct subintervals far apart beyond the actual
central moment.

Use the extra-coordinate stability inequality (FM2). At each
retained endpoint use the projected speed with factors
\(g(s)p_J(s)\exp(u^2/[2(1+r)])|ds/d\mathcal H^1|\), using the
orientation towards \(k\). Use bounded measurable compactly
supported speeds as justified in (FM2) and then approximate
unbounded \(L^2\) cutoffs by truncation, if needed. The normal
one-dimensional joint Gaussian kernel after the normal
conjugation is \((2\pi\sigma)^{-1}
\exp[-r(u-v)^2/(2\sigma^2)]\); the tangent kernel stays exactly
\(\pi_r^{(1)}\). The local term is bounded by the usual upper
score gradient \(a_{\max}=2r\phi(0)/\sigma\), the normal factor
\(\phi(0)e^{\beta U^2}\), and \(2\Theta(s)g(s)^2\).
The second projection Jacobian costs at most one. After the
constants cancel, (FM2) gives
\[
 Z\,\mathbb E_g\mathbb E[
    c_{st}\exp[-r(X_s-X_t)^2/(2\sigma^2)]\mid s,t]
  \le e^{\beta U^2}\int g^2\Theta\,d\gamma_1,\qquad
 c_{st}=\langle d_s,d_t\rangle ,
\]
where the two endpoint choices are conditionally independent.
There is no regularity assumption on the functions \(m,V,\Theta\).

Both tag vectors have projection \(\sqrt{3/2}\) on their common
unit bisector. The tangent OU kernel is positive semidefinite,
so the perpendicular components of
\(\mathbb E[d_s\mid s]\) contribute nonnegative energy. Hence
\(\mathbb E_g\mathbb E c_{st}\ge3/2\). Also
\[
 \mathbb E_g\mathbb E\big[c_{st}(X_s-X_t)^2\big]
  \le 2\mathbb E_g\big((m(s)-m(t))^2+3V(s)+3V(t)\big).
\]
Apply Jensen to the normal exponential with positive density
proportional to \(c_{st}\) in the joint endpoint law. For
\(C>0\) the function \(C\exp(-x/C)\) is increasing in \(C\)
and decreasing in \(x\ge0\). The preceding lower and upper
bounds therefore give (FM8).
[Projected speeds and stability](THREE_CELL_PROJECTED_INTERFACE_MULTIPLICITY.md)

## A test using unnormalized linear local probes

For any normal offset \(c\), let
\(b_2(s)=\int_{\mathrm{retained\ intervals}}(u-c)^2\,du\).
Apply (FM8) using tangent weight \(g(s)\ell(s)\), where the
new \(g\) is any nonnegative bounded function supported on
the observation interval. Write
\[
 Z_*=\langle g\ell,T_r(g\ell)\rangle,\qquad
 B_*=\langle gb_2,T_r(g\ell)\rangle.
\]
The moment in the exponent in (FM8) is at most \(6B_*/Z_*\),
because \((m(s)-m(t))^2\le
2[(m(s)-c)^2+(m(t)-c)^2]\), and both marginals coincide.
Consequently
\[
  \frac32 Z_*\exp\left(-\frac{4r B_*}{\sigma^2 Z_*}\right)
       \le e^{\beta U^2}\|g\ell\|_{L^2(\gamma_1)}^2 .          \tag{FM9}
\]
The weaker necessary inequality without a quotient in the
exponent is
\[
       \tfrac32 Z_*-\frac{6r}{\sigma^2}B_*
           \le e^{\beta U^2}\|g\ell\|_{L^2(\gamma_1)}^2 .
\]
When a whole observed fiber segment consists of complete
intervals of \(k\), both \(\ell(s)\) and \(b_2(s)\) are linear
probes of the actual label indicator on that segment. This
retains a single underlying assignment for the residual
width and the normal second moment.

## A measurable collar test on \([.892,.944]\)

Fix \(r\in[.892,.944]\), \(I=[s_c-3/2,s_c+3/2]\) with
\(|s_c|\le3/2\), and constants \(\lambda>0\), \(c\in\mathbb R\).
The following three Lebesgue probes are incompatible with
global maximality:
\[
 \begin{split}
 \left|\left\{s\in I:\int_{-.8}^{.8}1_{A_k}(s,u)\,du
                         <\lambda\right\}\right|
       &\le 3/200,\\
 \int_{I\times\{.8<|u|<1\}}1_{A_k}(s,u)\,ds\,du
       &\le 3/1000,\\
 \int_{I\times[-1,1]}(u-c)^2 1_{A_k}(s,u)\,ds\,du
       &\le \lambda\sigma^2/22 .
 \end{split}                                                  \tag{FM10}
\]
Thus the test uses length on most fibers and two area
integrals. It does not impose a graph, a fixed adjoining
label, or side purity on every section.

To choose a cutoff, average the measure of the \(s\)-fibers
whose one or both boundary points \((s,\pm U)\) carry label
\(k\), for \(.8<U<1\). By Fubini its average is at most
\((3/1000)/(.2)=3/200\). One can select a \(U\) with at
most this measure. For almost every such \(U\) the boundary
points are off all active ties for almost every \(s\), by
the nullity of the planar interfaces and Fubini. Together
with the first row in (FM10), this gives a set \(E\) with
\(|I\setminus E|\le3/100\) on which all the fiber \(k\)
intervals inside \([-U,U]\) are complete and \(\ell(s)\ge\lambda\).
The finite local piece data of the winner representation
justify the required coarea selection. Boundaries of measure
zero can be removed.

On the full interval take
\(g_0(s)=e^{s^2/4}\cos(\pi(s-s_c)/3)\), extended by zero,
and take \(g=g_0 1_E\). Write \(z=\|g_0\|_{L^2(\gamma_1)}^2
=(3/2)\phi(0)\).
Gaussian integration by parts gives
\[
   \frac{\int |g_0'|^2\,d\gamma_1}{z}
 \le \frac{(22/7)^2}{9}-\frac12+\frac9{16}+\frac3{40}.
\]
Indeed the centered sine density on a length-three interval
has ordinary variance \(9(1/12-1/(2\pi^2))<3/10\).
The tangent Hermite estimate \(1-r^n\le n(1-r)\) lower
bounds \(\langle g_0,T_rg_0\rangle\) by \(z\) minus the
gradient term times \(1-r\).

To account for excluded fibers without differentiating
the cutoff, use \(T_rg_0(s)\le T_r\exp(t^2/4)(s)\).
The exact one-dimensional Gaussian integral on the right is
\[
 (1-\sigma^2/2)^{-1/2}
          \exp[r^2s^2/(4(1-\sigma^2/2))].
\]
Since \(r^2/(1-\sigma^2/2)\le1\), the product
\(g_0(s)T_rg_0(s)\phi(s)\) is at most
\((17/16)\phi(0)\) on the band. Removing all pairs with at
least one excluded endpoint costs at most
\(2(17/16)\phi(0)|I\setminus E|\). Consequently
\[
                 Z=\langle g,T_rg\rangle>(41/50)z .
\]
The same bound on \(g_0T_rg_0\phi\) bounds the marginal
density in the normalized pair law of (FM8) by
\((17/16)\phi(0)/Z\). Since \(\ell(s)\ge\lambda\) on \(E\),
the last row of (FM10) implies
\[
 \mathbb E_{g}\,\mathbb E[(u-c)^2\mid s]
 \ \le\ \frac{(17/16)\phi(0)}{Z\lambda}
          \int_{I\times[-1,1]}(u-c)^2 1_{A_k}(s,u)\,ds\,du
 <\frac{\sigma^2}{24}.
\]
This bounds the moment in (FM8) by \(\sigma^2/4\). Its
left side divided by its right side exceeds
\[
 \frac32\Bigl(1-\frac{27}{946}\Bigr)\frac{41}{50}
             \Bigl(1-\frac{118}{750}\Bigr)>1.
\]
Here \(\beta\le27/946\), \(U\le1\), \(r\le118/125\), and
\(\Theta\le1\). This proves the claimed exclusion, with
strict ratio exceeding \(1.0068\).

## Replacing the fiber occupancy test by three area probes

The first line in (FM10) can be supplied by a near-saturation
moment test, with no pointwise slice estimates. Put
\[
 m_0=\frac13\int_{I\times[-.8,.8]}1_{A_k}\,ds\,du>0,\qquad
 P=\int_{I\times[-1,1]}(u-c)^2 1_{A_k}\,ds\,du .
\]
Then the following aggregate conditions suffice for the exclusion:
\[
 \int_{I\times\{.8<|u|<1\}}1_{A_k}\,ds\,du\le.003,\qquad
 P\le
 \min\left\{\frac{m_0^3}{4}\left(1+\frac1{320}\right),
                          \frac{m_0\sigma^2}{44}\right\}.       \tag{FM11}
\]
Indeed \(a(s)=\int_{-.8}^{.8}1_{A_k}(s,u)\,du\) has average
\(m_0\) on \(I\). The minimum second moment of any set of
Lebesgue length \(a\) is \(a^3/12\), by sorting about \(c\).
Thus the first bound on \(P\) gives
\[
 \mathbb E_I[a^3-m_0^3]
  =\mathbb E_I[(a-m_0)^2(a+2m_0)]
       \le m_0^3/320 .
\]
On \(a\le m_0/2\) the integrand on the right is at least
\(5m_0^3/8\), since the cubic Taylor deficit is decreasing
for \(0\le a\le m_0\). The fraction of subthreshold fibers
is therefore at most \(1/200\). Taking \(\lambda=m_0/2\)
now verifies (FM10). Thus ordinary local mass, outer guard
mass and the local normal second moment suffice when the
last is close to its sharp occupancy minimum. This does
not assert the near-saturation requirement for the remaining
moment regions.

As a nonempty family for (FM10), on \(I\times[-1,1]\)
let label \(k\) occupy one interval of length \(7/100\) on
every fiber, with center \(|m(s)|\le1/200\) outside an
arbitrary exceptional set of length at most \(6/25\), and
\(|m(s)|\le3/25\) on that set. There are no restrictions on
the adjoining labels and none outside the rectangle. Take
\(c=0,\ \lambda=7/100\). The moment divided by \(\lambda\)
is at most
\[
 3\left[\frac{(.07)^2}{12}+\frac1{200^2}
                   +\frac{2}{25}\left(\frac3{25}\right)^2\right]
      <\frac{1-(118/125)^2}{22}.
\]
It meets the test throughout the band, allowing arbitrary
spatial variation of the center on the exceptional fibers.

The connection still missing for unconditional continuation
is forcing (FM10) or (FM8) for nonsimplex candidates in the
unresolved radial moment regions. A radial width spectrum
does not determine the functions of a fixed Cartesian normal
fiber. The new comparison applies once shared spatial label
information yields the three probes. It does not infer a
collar from a radial width bound alone.

[Exact margin replay](check_three_cell_sliced_normal_moments.py).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_sliced_normal_moments.py
~~~
