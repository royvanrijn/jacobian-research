# Integrating the simplex in a mixed exchange probe

Let \(A\) and \(T\) be balanced planar global maximizers at the
same \(r\), with \(T\) the centered regular simplex. Embed their
label indicators \(a(x),b(z)\) on independent Gaussian planes and
put \(D=a(x)-b(z)\). Let \(B_T\) be the matrix of the three known
simplex centroids. Take any centered finite Gaussian polynomial
vector \(P(x)\) for the candidate and use the auxiliary probe
\(\lambda B_Tz\), where \(\lambda>0\). For
\[
 I(P,\lambda)=\min_{p\in\mathbf1^\perp}
       \mathbb E[-D\cdot(P(x)-\lambda B_Tz)+p\cdot D]_+
\]
the auxiliary integration is exact:
\[
 I(P,\lambda)
  =\min_p\sum_{i\ne j}\int_{A_i}
       J_k\bigl(p_i-p_j-(P_i-P_j)(x)\bigr)\,d\gamma_2(x),
                                                               \tag{XP1}
\]
where \(k=\lambda |b_i^T-b_j^T|\), independent of the pair, and
\[
  J_k(u)=\int_0^{u_+}(u-t)\,\frac{\phi(t/k)}k
                                  \Phi(t/(\sqrt3 k))\,dt .
\]
In fact, on \(z\in T_j\) the pair linear margin
\(\lambda(b_j^T-b_i^T)\cdot z\) is \(k\) times the inward
normal coordinate. If this coordinate is \(y\ge0\), the
tangential coordinate is at least \(-y/\sqrt3\). Integrating it
first gives the unnormalized margin density
\(t\mapsto k^{-1}\phi(t/k)\Phi(t/(\sqrt3 k))\) for \(t\ge0\).
Its right limit at zero is \(\phi(0)/(2k)>0\), whereas its
cumulative mass vanishes linearly there. This uses exactly one
simplex source, with no truncation requirement on \(P\) in this
identity beyond integrability.

## An optimized mixed dual cap

Let \(E=S_r(T)-1/3\), \(C_T=W_1(T)\), and let
\[
  K_A=\sum_{m\ge1}r^{-m}\|\Pi_mP\|_2^2,\qquad
  L_A=\langle a,P\rangle.
\]
Maximization of the linear dual over balanced signs equals
\[
 \sup_{\mathbb E[hD]=0}\langle hD,P(x)-\lambda B_Tz\rangle
                       =L_A+\lambda C_T+2I(P,\lambda).
\]
Indeed the support for a fixed price is the expectation of the
absolute priced score. Its minimizer exists by coercivity on the
centered price plane, and the zero level can be purified separately
for each occupied value of \(D\) as in (SX6). By (SX5), the squared
norm of \(T_{\sqrt r}(hD)\) is at most \(2E\). Taking the
\(T_{\sqrt r}\)-inverse of the finite probe and using
Cauchy–Schwarz gives
\[
 2I(P,\lambda)\le
       \sqrt{2E(K_A+\lambda^2 C_T/r)}
                                  -L_A-\lambda C_T.           \tag{XP2}
\]
The right side is minimized at
\(\lambda=r\sqrt{K_A/(2E-r C_T)}\) if \(K_A>0\), since \(E\ge r C_T>0\).
At that choice it equals
\(\sqrt{(2E-r C_T)K_A}-L_A\).
Other positive values of \(\lambda\) can be retained since
the penalty on the left also changes with \(\lambda\).

For example, if \(P=T_r H_A a\) where \(H_A\) is a centered
finite Hermite-space orthogonal projector commuting with \(T_r\),
then \(K_A=L_A=\|T_{\sqrt r}H_Aa\|_2^2\).
At \(\lambda=r\), the probe is \(T_r\) applied to an
orthogonal projection of \(D\) on its pure \(x\) selected
modes and its pure \(z\) first-degree modes. Consequently the
stronger quadratic-head expansion also gives
\[
 I(P,r)+\tfrac14
     \|\mathcal P T_{\sqrt r}[(h-1)D]\|_2^2
       \le \tfrac14(2E-K_A-rC_T),
\]
where \(\mathcal P\) is this product-space projector and \(h\) is
a balanced optimizing sign. Thus (XP1) directly applies to any
selected finite candidate score alongside the simplex's first mode.

## Explicit cubic control for affine probe scores

Suppose \(P_i(x)=a_i\cdot x\) for three centered slopes whose
label map has rank two. Put \(d=\min_{i\ne j}|a_i-a_j|>0\) and
\(L=\phi(0)/d\). For a price attaining the minimum in (XP1),
let \(Y\) choose the greatest affine score \(P_i-p_i\), and
write \(\delta=\gamma_2(A\ne Y)\). On each \(A_i\cap Y_j\),
\(j\ne i\), the positive violation
\(p_i-p_j-(P_i-P_j)\) has pushforward density at most \(L\).
Since \(J_k\) is nondecreasing there, the contribution of
a piece of mass \(m\) is at least
\(L\int_0^{m/L}J_k(u)\,du\), by packing the projected mass at
zero. These six contributions are among those of (XP1), and
the six masses sum to \(\delta\). Jensen gives
\[
 I(P,\lambda)\ \ge\ 6L\int_0^{\delta/(6L)}J_k(u)\,du .        \tag{XP3}
\]
For \(0\le t\le1/(6L)\), the margin density in (XP1) is at least
\(\phi(0)\exp[-1/(72L^2 k^2)]/(2k)\). Since \(\delta\le1\),
\[
 I(P,\lambda)\ \ge\
   \frac{d^2}{432k\phi(0)}
       \exp\!\left[-\frac{d^2}{72\phi(0)^2 k^2}\right]\delta^3 .
                                                               \tag{XP4}
\]
This construction avoids fitting three unrelated pair thresholds
and subsequently forcing their cycle sum to zero. The common
prices already come from the balanced swap constraint.

There exists a balanced affine winner partition \(Y^\flat\)
with the same slopes as \(Y\), by minimizing the integrated
maximum plus the quotas on the centered price plane as in (SX4).
Under this price adjustment, changed labels always move strictly
from a larger price increment to a smaller one. The label
transfer graph is acyclic. Decomposing its directed flow
into paths from net sources to net sinks, a path uses at most
two edges. Thus \(\gamma_2(Y\ne Y^\flat)\) is at most twice
the positive mass excess of \(Y\) relative to balance. The excess
is at most \(\delta\), so \(\gamma_2(Y\ne Y^\flat)\le2\delta\).
It follows that
\(\gamma_2(A\ne Y^\flat)\le3\delta\).
The right side of (XP4) can therefore use
\(\gamma_2(A\ne Y^\flat)^3\) with the coefficient divided by
\(27\). If the slopes are a common positive multiple of
simplex centroids, \(Y^\flat\) is that oriented simplex.
Indeed its balanced affine objective agrees with the pointwise
maximum at the zero prices, and equality of the integrals
forces the same label almost everywhere.
