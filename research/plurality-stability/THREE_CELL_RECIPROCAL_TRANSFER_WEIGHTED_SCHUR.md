# Weighted tangential Schur comparison for the full-depth reciprocal branch

Use the reciprocal transfers and leakage decomposition of [the direct
comparison](THREE_CELL_RECIPROCAL_TRANSFER_LEAKAGE.md) for \(r_0=\sqrt{2\log 2}\le |x|\le R\) and
\(z\ge\sqrt3|t|\) about one reference outgoing ray. Require each
of their masses \(m_+,m_-\) in \([6/25000,\,13/50000]\), and require
the remaining transfers to have total mass at most \(\delta\) and be
supported in \(B_1\). There is no depth restriction on the two main
transfers. The following comparisons against the centered
simplex are strict for every balanced partition in their scopes.

| Correlations | Main support radius \(R\) | Leakage cap \(\delta\) | Directed lower deficit |
|---|---:|---:|---:|
| \([.90,.91]\) | 2.80 | \(1/100000\) | \(>9.88\cdot10^{-8}\) |
| \([.90,.91]\) | 2.95 | \(3/1000000\) | \(>1.07\cdot10^{-8}\) |
| \([.90,.95]\) | 2.60 | \(1/100000\) | \(>4.50\cdot10^{-8}\) |
| \([.90,.95]\) | 2.70 | \(1/200000\) | \(>2.33\cdot10^{-8}\) |

In particular the third row covers the entire mixed-transfer
\(R=2.4\) geometric family from the fixed-rate numerical pilot,
including its four supported collar leakages of up to
\(2.5\cdot10^{-6}\) each. These comparisons impose no winner
hypothesis and do not assume that the placements of the two reciprocal
transfers match under reflection. The orbit-mismatch argument in the
companion direct comparison still gives \(d(A,\operatorname{Orb}T)
\ge m_++m_--\delta\). The claims concern this geometric class. They leave
other candidate geometries and correlations open.

## Shallow part

Put \(\sigma=\sqrt{1-r^2}\) and
\(E_s=E\cap\{0<|t|\le h\}\) for either oriented main transfer \(E\).
Use \(z_0=\sqrt{r_0^2-h^2}\) and choose a rational \(z_*<z_0\).
The \(z\)-support of this thin piece is contained in \(I=[z_*,R]\).
Define
\[
             w(z)=\int 1_{E_s}(z,t)\,d\gamma_1(t).
\]
One-dimensional layer cake gives
\(\int |t|1_{E_s}(z,t)\,d\gamma_1(t)\ge w(z)^2/(2\phi_1(0))\).
By the reflected score bound from the direct comparison, its
score regret is consequently at least
\[
    L_s\ge \frac{c_s(r)}{2\phi_1(0)}\|w\|_2^2,\qquad
    c_s(r)=\frac{\Phi(r z_*/\sigma)
                      [2\Phi(r h/\sigma)-1]}h.
\]
The normal factor of the Mehler kernel for \(|t|,|t'|\le h\)
is bounded by \(\sigma^{-1}\exp[r h^2/(1+r)]\).
Factoring the two coordinates then gives
\[
 Q_r(1_{E_s})\le
 \frac{\exp[rh^2/(1+r)]}{\sigma}
       \langle w,T_r w\rangle .
\]
If \(\kappa\) is an upper bound on
\(\|1_I T_r1_I\|_{\mathrm{op}}\) on a band \([a,b]\), then
\[
 Q_r(1_{E_s})\le \theta_s L_s,\qquad
 \theta_s=
 \frac{\exp[bh^2/(1+b)]\,\kappa}
 {a\Phi(a z_*/\sqrt{1-a^2})
       \exp[-b^2h^2/(2(1-b^2))]} .
\]
Indeed \(2\Phi(u)-1\ge 2u\phi_1(u)\) for \(u\ge0\);
insert this in \(c_s(r)\), cancel \(\sigma\), and bound the
remaining factors in the indicated directions.

## Full depth and leakage

Let \(E_d=E\setminus E_s\), with masses \(m_s,m_d\).
The positive Mehler kernel and its bound \(M_b(R)\) imply
\[
 Q_r(1_E)-Q_r(1_{E_s})
   \le M_b(R)(2m_s+m_d)m_d
   \le 2 M_b(R)m_{\max}m_d .
\]
For \(m_{\max}=13/50000\) the last term is at most \(\theta_d L_d\)
where \(\theta_d=2 M_b(R)m_{\max}/(c h)\), with \(c\) the
direct comparison's uniform score-depth coefficient on this band.
Here \(L_d\ge c h\,m_d\). Thus every sign satisfies
\(Q_r(1_E)\le \theta L_r(E)\), with
\(\theta=\max(\theta_s,\theta_d)\).
This estimates the shallow–deep cross term as well as the deep
self term and uses the same side's total mass. The cross interaction
of the two opposite label-transfer vectors is nonpositive.
Writing \(L_E=L_r(E_+)+L_r(E_-)\), it follows that
\(Q_r(f_E)\le \theta\,2L_E\).

As in the direct comparison,
\[
 2L_E\ge B_0:=\frac{c}{C}\,2(6/25000)^2,\quad
 C=\phi_1(0)[\Phi(R)-\Phi(z_0)],\qquad
 Q_r(f_F)\le 2M_b(1)\delta^2 .
\]
The triangle inequality in the positive OU energy seminorm
gives the following deficit lower bound when the bracket is positive:
\[
 S_r(T)-S_r(A)\ge B_0
        \left[1-\left(\sqrt\theta+
              \sqrt{2M_b(1)/B_0}\,\delta\right)^2\right].
\]
The checker also verifies \(m_{\max}<Ch\), which is the strict
layer-cake entrance for the displayed lower bound on \(L_E\).

## Exact finite one-dimensional Schur test

Partition \(I\) into 64 equal intervals \(I_i\).
For \(r\in[a,b]\), \(z\in I_i\), bound the normal probability
\(\Pr(N(rz,1-r^2)\in I_j)\) uniformly by \(P_{ij}\).
Use the independent enclosures
\[
  \mu\in[a\,\inf I_i,b\,\sup I_i],\qquad
  \sigma\in[\sqrt{1-b^2},\sqrt{1-a^2}].
\]
At each fixed variance the probability is largest at the
mean closest to the midpoint of \(I_j\), obtained by clamping
that midpoint to the mean interval. If this mean is inside
\(I_j\), the variance maximizing the probability is the smallest
variance. Otherwise, write \(0<u<v\) for the two distances
from the chosen mean to the endpoints. The only possible
interior maximum over \(\sigma\) occurs at
\(\sigma_*=\sqrt{(v^2-u^2)/(2\log(v/u))}\).
This comes from differentiating
\(\Phi(v/\sigma)-\Phi(u/\sigma)\).
Use the nearest permitted endpoint when it is outside the
variance interval. Whenever directed comparison leaves the
location uncertain, the unrestricted maximum at \(\sigma_*\)
is safe as well.

The checker computes these cellwise probabilities in Arb and
encloses them upwards by fixed-denominator dyadics \(P_{ij}\).
For positive integer weights \(W_i\), a valid Schur bound is
\[
           \kappa=\max_i\frac{\sum_jP_{ij}W_j}{W_i}.
\]
Indeed view \(W\) as the corresponding positive step function
on \(I\). Pointwise \(T_r(W1_I)\le \kappa W\) on \(I\), and the
restricted kernel is symmetric and nonnegative. Apply
\(2|g(x)g(y)|\le g(x)^2 W(y)/W(x)
+g(y)^2 W(x)/W(y)\) to its quadratic form.
Weights are proposed by 35 exact integer power iterates.
Their converging to a particular eigenvector is unnecessary.
The ratio test is computed as an exact rational number.
The last two table rows use the twenty consecutive rational
subintervals \([n/400,(n+1)/400]\), \(360\le n<380\).
No interpolation between sampled point certificates is used.
The standalone directed scalar and matrix comparison is replayed
by [the directed checker](check_three_cell_reciprocal_transfer_weighted_schur.py).
