# A price-free continuous winner test for one active interface

Fix \(.90\le r\le .91\), \(d=1-r^2\), and the centered reference
three-sector simplex \(T\). Orient coordinates \((z,t)\) so the outgoing
\(1,2\) ray is the positive \(z\) axis and \(T_1\) is on its positive
\(t\) side. Put
\[
 \Omega=\{z\ge\sqrt3|t|\},\qquad
 \tau_\pm=(-1/2,\pm\sqrt3/2).
\]
The remaining rays are the \(1,3\) and \(2,3\) interfaces in directions
\(\tau_+\) and \(\tau_-\), respectively. Let \(A\) be an ordinary
balanced Gaussian noise-stability maximizer. Call a mismatch good if
it lies in \(\Omega\) and exchanges labels 1 and 2. Denote the good set
by \(E\), the remaining mismatch set by \(F\), and define the weighted
normal transfer moment
\[
 W(E)=\int_E |t|\exp[-(5/2)|x|^2-(9/4)z]\,d\gamma_2(x).
\]
Then every such maximizer satisfies
\[
                   \frac25 W(E)\ \le\ 700\gamma_2(F).             \tag{FW1}
\]
The two mirrored versions obtained by cyclic relabeling also hold.
This excludes every nonzero mismatch whose entire support is a
binary transfer in one 60-degree pair cone, even if the transfer
extends to infinity. It also excludes positive-width nearby families
with sufficiently small leakage. In particular, \(\gamma_2(E\cap B_{3/2})
\ge 1/2000\) and \(\gamma_2(F)\le 10^{-14}\) are incompatible with
maximality throughout the band. The zero-leakage conclusion for actual maximizers also follows from
the [single-fixed-cell result (G16)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-simplex-cell-determines-the-whole-partition).
The flow test gives a finite signed score row and a directed bound
with positive leakage.

## Exact volume-preserving flow test

For the two spectator rays use orthonormal coordinates \((s,y)\)
centered at the origin with normal coordinate \(y\) pointing into
the incident nonspectator label \(i\). Define compact cutoffs
\[
 \begin{split}
 \psi(s)&=64q^3(1-q)^3,
       \quad q=5(s-3/5)\in[0,1],\\
 \zeta(y)&=(1-400y^2)^3,\quad |y|\le1/20,
 \end{split}
\]
and extend both functions by zero. Write \(\Psi=\psi(s)\zeta(y)\) and
\[
       V_s=-\phi_2^{-1}\partial_y\Psi,\qquad
       V_y=\phi_2^{-1}\partial_s\Psi
\]
in each collar, setting \(V\) equal to zero elsewhere. These collars
are disjoint and avoid \(\Omega\), since the projection on either
\(\tau_\pm\) of points in \(\Omega\) is nonpositive. Each collar contains
only its two incident reference labels. Both cutoffs are \(C^2\),
\(V\) is \(C^1\), and \(\operatorname{div}(\phi_2 V)=0\), so its
flow preserves each Gaussian label mass.

Write \(f=1_A-1_T\). Differentiating the stability of the pushforward
partition at zero gives
\[
             \sum_i\int 1_{A_i} V\cdot\nabla T_r1_{A_i}\,d\gamma_2=0.
\]
Indeed the transported Mehler kernel can be differentiated in each
endpoint. Derivative kernels are absolutely integrable on these
bounded observation collars. This argument requires no interface
smoothness and eliminates prices by Gaussian volume preservation.
The equation also holds for any partition stationary under all
compact Gaussian-volume-preserving flows.

By applying divergence theorem on the two reference phases in
each collar, for any smooth score vector \(U\) one has
\[
 \sum_i\int 1_{T_i} V\cdot\nabla U_i\,d\gamma_2
    =-\sum_{(i,\tau)=(1,\tau_+),(2,\tau_-)}
           \int\psi'(s)(U_i-U_3)(s\tau)\,ds .
\]
For \(U=T_r1_T\) this is zero because each pair score ties on its ray.
For \(U=T_r f\) it gives the following exact linear probe condition:
\[
 \left|
 -\sum_{(i,\tau)=(1,\tau_+),(2,\tau_-)}
    \int\psi'(s)T_r(f_i-f_3)(s\tau)\,ds
 \right|
 \le k_r\int_{\mathrm{collars}}|V(x)|1_{\{A\ne T\}}\,d\gamma_2(x),
 \qquad
 k_r=\frac{r}{\sqrt d}\sqrt{\frac2\pi}.                            \tag{FW2}
\]
For the right side, the error is the integral with
\(f_i V\cdot\nabla T_r1_{A_i}\). On a transfer it is the derivative of
one actual pair score, whose Lipschitz constant is bounded by \(k_r\).
For a fractional assignment stationary under these flows, the
right side instead uses the linear outgoing transfer probability.
In (FW2) both sides are linear tests after taking the two signs.
The signed score feature can be retained jointly with ordinary panel
masses and weighted first moments, using only linear assignment features. At a fixed source point the integral of
\(\psi'(s)M_r(s\tau,x)\) is a polynomial times a shifted Gaussian in
the observation variable \(s\). Thus its two exact endpoint
primitives come from the usual one-dimensional Gaussian moments.

## Sign in the pair cone and explicit leakage bound

Write \(f=(u,-u,0)+k\) with \(u=-\operatorname{sign}(t)1_E\) and \(k\)
supported on \(F\). The good part of the linear probe inside the
absolute value in (FW2) is
\[
 I=\int\psi(s)\frac{d}{ds}
       \big[(T_ru)(s\tau_+)-(T_ru)(s\tau_-)\big]\,ds.
\]
For a source \(x=(z,t)\in E\), the integrand before differentiation
is
\[
  -\frac2d\exp\left(-\frac{r^2(|x|^2+s^2)}{2d}
                    -\frac{rsz}{2d}\right)\sinh(Bs),\qquad
  B=\frac{r\sqrt3|t|}{2d}.
\]
Its derivative is positive. In fact the derivative is the same
positive prefactor without the minus sign multiplied by
\[
 \frac{r^2s}{d}+\frac{rz}{2d}-B\coth(Bs)
 \ \ge\ \frac{r^2s}{d}-\frac1s\ \ge\frac89
 \qquad(3/5\le s\le4/5).
\]
Use \(B\coth(Bs)\le B+1/s\) and \(B\le rz/(2d)\).
At \(B=0\) the derivative is zero and the lower bound is
interpreted through the product with \(\sinh(Bs)\).
Also \(\sinh(Bs)\ge Bs\). Apply the endpoint constants
\[
 \frac{r^2}{2d}<\frac52,\quad
 \frac{r^2s^2}{2d}<\frac85,\quad
 \frac{rs}{2d}<\frac94,\quad
 \int\psi(s)\,ds=\frac{16}{175}.
\]
The resulting multiplier of \(W(E)\) is greater than \(2/5\),
as checked in the attached scalar replay.

The leakage term in the linear probe is at most
\(8\sup_\tau\sup_{3/5\le s\le4/5}\|M_r(s\tau,\cdot)\|_\infty
\,\gamma_2(F)\).
Indeed there are two rays, each \(\int|\psi'|=2\), and
\(|k_i-k_3|\le2\,1_F\).
The Mehler supremum is at most \(\exp((4/5)^2/2)/(1-.91^2)<8.02\).
For the right side of (FW2), the collar cutoffs satisfy
\(\|\psi'\|_\infty<18\), \(\|\zeta'\|_\infty<35\),
and \(\phi_2^{-1}<9\); thus \(\|V\|_\infty<360\).
Also \(k_r<44/25\). All transfers in the collars belong to \(F\).
The total error is less than
\((8\cdot8.02+634)\gamma_2(F)<700\gamma_2(F)\),
proving (FW1).

For the displayed positive-width example, the elementary
Gaussian strip estimate
\(\gamma_2(|t|\le h)\le2\phi_1(0)h\) and layer cake give
\(\int_{E\cap B_{3/2}}|t|\,d\gamma_2
\ge (1/2000)^2/(4\phi_1(0))\).
On \(B_{3/2}\cap\Omega\) the exponential weight in \(W(E)\)
is at least \(e^{-9}\). Thus the left side in (FW1) exceeds
\(700\cdot10^{-14}\).

This test can be applied on coarse boxes whose leakage and
weighted normal transfer features are already retained. For a test
of a much broader geometry use the signed linear score probe in
(FW2), without taking the absolute worst-case leakage estimate
that yields (FW1). The remaining core comparison requires additional tests beyond
the three one-cone inequalities.

[Directed scalar replay](check_three_cell_flow_winner_cut.py)

## Joint core stationarity using the affine interaction moments

This note extends the exact price-free flow row \(FW2\) by retaining
its actual-score term instead of using a worst-case bound in the
collars. Use the same candidate and cutoff as in [(IC4)](THREE_CELL_RELATIVE_RADIAL_CUTOFF.md) and the
weighted affine interaction enclosure. Let \(f=1_A-1_T\),
\(d=1-r^2\), and take any compact \(C^1\) Gaussian-divergence-free
field \(V\) supported in \(B_1\) whose derivative is Lipschitz.
The collar fields from FW2 satisfy these hypotheses. Write
\[
 \ell_V(f)=\sum_i\int
 \left[1_{T_i}\,V\cdot\nabla T_r f_i
       + f_i\,V\cdot\nabla T_r1_{T_i}\right]d\gamma_2 .
\]
This is a linear feature of the same assignment. In the first
summand, one may integrate by parts on the reference regions and
store the resulting smoothed one-dimensional trace probe.
Define the symmetric multiplier
\[
 C_V(x,y)=\frac{r}{2d}
       \big[V(x)\cdot(y-rx)+V(y)\cdot(x-ry)\big].
\]
Differentiating stability as in FW2 and using stationarity of
both \(T\) and \(A\) under \(V\) gives the exact equation
\[
 \ell_V(f)+
 \iint f(x)\cdot f(y)M_r(x,y) C_V(x,y)
                 \,d\gamma_2(x)d\gamma_2(y)=0.                  \tag{FQ1}
\]
Indeed \(\nabla_x\log M_r(x,y)=r(y-rx)/d\) and the two
orders agree by symmetry. This uses a single candidate
partition, includes its actual score rather than a score-radius
surrogate, and contains no price variables.

### Exact cutoff-tail charge

Use the IC4 cutoff \(\chi\), which equals one on \(B_9\) on
the lower band and \(B_{13}\) on the upper band. Multiplying both
defects in the quadratic of (FQ1) by \(\chi\) leaves each
endpoint involving \(V\) unchanged. The change is exactly
\[
 \sum_i\int f_i V\cdot\nabla T_r((1-\chi)f_i)\,d\gamma_2.
\]
At a transfer, after summing the labels, the conditional
source integrand has absolute value at most two and is
supported on \(\{|y|\ge9\}\). For \(x\in B_1\) and
\(.90\le r\le .95\), the conditional Gaussian coordinate
\(Z=(y-rx)/\sqrt d\) on this support satisfies
\(|Z|\ge8/\sqrt{.19}\). Differentiating along \(V/|V|\)
introduces the factor \(r/\sqrt d\) times a unit Gaussian
coordinate. Cauchy–Schwarz and the exact planar Gaussian
radial tail thus make the absolute error at most
\[
   \frac{20}{3}\exp[-1600/19]\int |V|1_{\{A\ne T\}}\,d\gamma_2
   <10^{-35}\int |V|1_{\{A\ne T\}}\,d\gamma_2.                       \tag{FQ2}
\]
The same estimate holds for fractional assignments with the
outgoing transfer probability in place of mismatch. For
calculations using \(\ell_V(f)\) only inside the core, the first
linear summand also permits the same cutoff because \(1_T\)
in the observation collar can be paired with the contribution
of \(f\) outside \(B_9\). The absolute tail for that linear
summand is bounded by the same coefficient times
\(\int |V|\,d\gamma_2\). The second linear summand is supported
where \(V\ne0\).

### Reuse of the core moments

With the normalized weighted label transfer
\(g=\chi(2\pi)^{-1/2}\exp(-|x|^2/[2(1+r)])f\) and
\(\lambda^2=d/r\), the compact quadratic in (FQ1) is
\[
             r^{-1}\iint g(x)\cdot g(y) B_V(x,y)\,dx\,dy ,
 \qquad B_V(x,y)=K_\lambda(x-y) C_V(x,y).
\]
For each pair \(C,D\) of compact panels, Taylor expand
\(B_V(x,y)\) to first order at \((c_C,c_D)\) in four
dimensions. The expansion uses only the same weighted means
\(m_C\) and first moments \(v_{Cj}\) as the affine interaction
enclosure for IC4. Its block contribution is
\[
 \frac1r\left[
 B_V(c_C,c_D)m_C\cdot m_D+
 \sum_j\big((\partial_{x_j}B_V)(c_C,c_D)v_{Cj}\cdot m_D+
           (\partial_{y_j}B_V)(c_C,c_D)m_C\cdot v_{Dj}\big)\right].
\]
If \(H_{CD}^V\) bounds the Lipschitz constant of the kernel
gradient on the convex enclosing cell product, the absolute
block error is at most
\[
 \frac{H_{CD}^V}{r}(h_C^2+h_D^2)D_C D_D,                           \tag{FQ3}
\]
where \(D_C\) is the same weighted outgoing-transfer mass
used in the affine interaction enclosure. The
\(1/2\) in Taylor multiplies
\(\int_C |g|\int_D |g|\le 2D_C D_D\).
One may compute \(H_{CD}^V\) from a directed Hessian bound
on each smooth piece of the cutoff field; crossing interfaces
between these pieces is allowed because the first derivative
is continuous and piecewise Lipschitz. If neither source
panel intersects the support of \(V\), and the chosen centers
and convex cells also avoid it, the block is zero.

Thus equations (FQ1)–(FQ3) add a pair of finite linear rows
in the *same pair lift* as the weighted stability inequality,
once the listed linear score moments and local nonnegative
transfer products are retained. The kernel tables differ.
A candidate is tested with both signs of (FQ1) and the same
nonnegative error budget. This is a joint model ingredient;
no numerical exclusion with these strengthened quadratic
stationarity rows has yet been reported.
