# Exact finite Gaussian tilts between correlation anchors

Let \(A\) be an ordinary balanced planar partition, \(0<r<1\)
a base correlation, and \(0<s<1\) a correlation at which the
centered regular simplex \(T\) is globally optimal. An affine
change of \(A\) gives a finite test at \(s\) in terms of ordinary
and correlated moments at the base rate \(r\). The coefficients
below use the actual value of \(s\). They incur no correlation
Taylor error.

## Normalized Gaussian density change

Under the original \(r\)-correlated Gaussian law of \(X,Y\), put
\[
  Z=\frac{X+Y}{\sqrt{2(1+r)}},\qquad
  W=\frac{X-Y}{\sqrt{2(1-r)}},\qquad
  G=1_{\{A(X)=A(Y)\}} .
\]
Then \(Z,W\) are independent planar standard Gaussians.
For \(\lambda>0\) and \(b\in\mathbb R^2\), let
\(B_i=\lambda A_i+b\). Its exact quota and pair probability are
\[
 m_i(B)=c_1\mathbb E[1_{A_i}(X)e^{L_1(X)}],\qquad
 S_s(B)=c_2\mathbb E_r[G e^{L_2(Z,W)}],
                                                               \tag{DT1}
\]
where
\[
\begin{split}
 L_1(x)&=(1-\lambda^2)|x|^2/2-\lambda b\cdot x,
 &c_1&=\lambda^2e^{-|b|^2/2},\\
 L_2(z,w)&=a_+|z|^2+a_-|w|^2
             -\frac{\lambda\sqrt{2(1+r)}}{1+s}b\cdot z,
 &c_2&=\frac{\lambda^4(1-r^2)}{1-s^2}e^{-|b|^2/(1+s)},\\
 a_+&=\tfrac12\left(1-\lambda^2\frac{1+r}{1+s}\right),
 &a_-&=\tfrac12\left(1-\lambda^2\frac{1-r}{1-s}\right).
\end{split}
\]
These identities follow by mapping each endpoint by
\(x\mapsto\lambda x+b\) in the \(s\)-correlated integral.
Its determinant is \(\lambda^4\), and the midpoint and
difference densities are independent. Mapping a single
endpoint gives the analogous \(\lambda^2\) formula.
Both \(c_j e^{L_j}\) integrate to one under their base laws.

Let \(P_N(z)=\sum_{k=0}^N z^k/k!\). For any positive odd integer
\(N\), \(P_N(z)\le e^z\) for every real \(z\), by the integral
Taylor remainder of order \(N+1\). Set
\[
 \ell_i=c_1\mathbb E[1_{A_i}P_N(L_1)],\qquad
 P=c_2\mathbb E_r[G P_N(L_2)],\qquad
 \tau_j=1-c_j\mathbb E P_N(L_j).
\]
Thus \(\ell_i\le m_i(B)\) and \(P\le S_s(B)\), with
\[
   \sum_i(m_i(B)-\ell_i)=\tau_1,\qquad
                    0\le S_s(B)-P\le\tau_2 .                   \tag{DT2}
\]
The two omitted total masses \(\tau_j\) are exact Gaussian
polynomial calculations. The last estimate uses \(0\le G\le1\).
The inequalities remain valid if \(\ell_i\) is replaced by any
certified lower bound on it and then clipped at zero.

An exactly balanced recoloring of \(B\) changes Gaussian label
mass \(d=1-\sum_i\min(m_i(B),1/3)\). It exists by transferring
from the surplus labels to the deficit labels in the nonatomic
Gaussian space. The change in stability is at most \(2d\) by the
union bound on the two endpoints. Consequently an actual \(A\)
must obey the finite-anchor test
\[
 \boxed{\quad
 P-2\left(1-\sum_i\min(\max(0,\ell_i),1/3)\right)\le S_s(T).
 \quad}                                                        \tag{DT3}
\]
If the quotas of \(B\) are exact, the cost term is zero. At a
simplex tie, (DT3) gives a restriction using the same joint
label variables as the dilation probe. It is also valid if
\(A\) fails stationarity, provided \(s\) is simplex-optimal.
In particular, one may use an unconditional lower anchor.
For a rightmost contact, every higher rate is also an anchor
by definition.

Each monomial contribution to \(P\) that uses a product
\(X^\alpha Y^\beta\) is a shared quadratic moment of the
ordinary assignment:
\[
 \mathbb E_r[G X^\alpha Y^\beta]
   =\sum_i \left\langle
        T_{\sqrt r}(X^\alpha 1_{A_i}),\,
        T_{\sqrt r}(X^\beta 1_{A_i})
                    \right\rangle_\gamma.
\]
To see this, condition the two endpoints on their common
standard Gaussian latent variable and use independence given
that variable. Thus a moment enclosure for (DT3) can use one
shared matrix for all weighted label functions instead of
assigning independent error to the \(s\)-score. The loss term
uses ordinary one-point weighted moments of the same labels.

## Matching the difference variance

If \(s\ne r\), take
\[
 \lambda^2=\frac{1-s}{1-r},\quad
 b=\frac{1-\lambda^2}{\lambda}p,\quad
 a_1=\frac{s-r}{2(1-r)},\quad
 a=\frac{s-r}{(1-r)(1+s)},\quad
 u=\sqrt{\frac{1+r}{2}}\,p .
\]
Then \(a_-=0\) and completing the squares in (DT1) reduces
the two likelihood ratios to
\[
  C(a_1,p)e^{a_1|X-p|^2},\qquad
  C(a,u)e^{a|Z-u|^2},\qquad
  C(t,v)=(1-2t)\exp\!\left(-\frac{t|v|^2}{1-2t}\right).
                                                               \tag{DT4}
\]
Both exponents are below the Gaussian integrability threshold
because \(s<1\) and \(\lambda^2>0\). For a planar standard Gaussian
\(Z\), its displaced radial moments are explicit:
\[
 \frac{\mathbb E|Z-v|^{2k}}{k!}
   =\sum_{j=0}^k 2^{k-j}\binom{k}{j}\frac{|v|^{2j}}{j!}.
\]
This follows from the power series of
\(\mathbb E e^{t|Z-v|^2}=(1-2t)^{-1}
\exp(t|v|^2/(1-2t))\) at zero. At \(p=0\) the exact bounds
in (DT2) simplify to \(\tau_1=(2a_1)^{N+1}\) and
\(\tau_2=(2a)^{N+1}\). For example, on \(.90\le r\le .91\)
with \(s=.88\), \(2|a|\le .06/[.09(1+.88)]<.355\) and
\(2|a_1|\le1/3\), so \(N=19\) gives
\(\tau_2<2\cdot10^{-9}\) and \(\tau_1<3\cdot10^{-10}\).
These are errors of the total tilt approximation. They
are distinct from the actual quota displacement in (DT3).

When the centroid map \(p\mapsto(\langle m_i,p\rangle)_i\),
\(m_i=\int_{A_i}x\,d\gamma_2\), has full rank on the centered
label plane, (DT4) admits locally exact balance. Regard
\(a_1\) as the rate parameter and divide the two independent
quota deviations \(m_i(B)-1/3\) by \(a_1\). The divided
expressions extend real-analytically through \(a_1=0\).
Their limiting value is \(-d_i-2m_i\cdot p\) with
\(d_i=\int_{A_i}(2-|x|^2)\,d\gamma_2\). This follows by
differentiating the normalized weight (DT4). At the
unique solution of \(m_i\cdot p=-d_i/2\), the derivative in
\(p\) of the divided expressions is the invertible map
\(-2(m_i\cdot p)_i\). The analytic implicit function theorem
then gives an exact balanced choice \(p(a_1)\) on some
neighborhood of zero. Differentiability of the quotas
here comes from Gaussian exponential integrability and
requires no interface chart. At finite anchors outside this
neighborhood the explicit mass repair (DT3) still applies.
This comparison complements the local shape–correlation
estimate with canceled shape Hessian.
[Finite balanced dilation at nearby rates](THREE_CELL_FINITE_ANCHOR_DILATION.md)

## Directed tests against the retained relaxed families

For the two retained relaxed reweightings
\(F_i=1_{T_i}+\sum_{n\ge1}\delta_n\Pi_n1_{T_i}\), let
\(c=\lambda^{-2}\) and use only centered dilations \(b=0\).
By the \(120^\circ\) symmetry and exact label sum their
component means remain \(1/3\) at every scale. In the
formal deformed field \(F_i(\sqrt c\,x)\), each change of
degree \(n>0\) is still a multiple of \(\Pi_n1_{T_i}\),
with coefficient
\[
  \widetilde\delta_n
   = c^{n/2}\sum_{j\ge0}\delta_{n+2j}
                          \frac{(n/2)_j}{j!}(1-c)^j.            \tag{DT5}
\]
Only finitely many terms appear. For the proof, a harmonic
of absolute frequency \(m\) in the degree-\(n\) Laguerre
basis has \(n=m+2k\). Scaling \(x\) by \(\sqrt c\) sends
\(t=|x|^2/2\) to \(ct\) and multiplies the radial powers
by \(c^{m/2}\). The polynomial formula is
\[
 L_k^m(ct)=\sum_{\ell=0}^k
     \binom{k+m}{k-\ell}c^\ell(1-c)^{k-\ell}L_\ell^m(t),
\]
as follows by summing both sides against a power of an
auxiliary variable and using the Laguerre generating
function. Multiply by the simplex coefficient of mode
\(m\) in (RW2) before squaring, and divide by its coefficient
at the target degree \(m+2\ell\). The remaining ratio is
\((m/2+\ell)_{k-\ell}/(k-\ell)!\), depending only on the
target degree and its gap. The angular constant mode is
unchanged by the reweighting.

The tilted stability difference from \(T\) therefore equals
\(\sum_{n\ge1}s^n W_n(T)(2\widetilde\delta_n+
\widetilde\delta_n^2)\). The directed checker bounds this
from below by its linear term in \(\widetilde\delta_n\).
For \(s<r\) using (DT4), \(c=(1-r)/(1-s)<1\), so each
coefficient of \(\delta_n\) in the linear term is positive.
With \(\delta_n=\sqrt{1+\varepsilon c_n/W_n(T)}-1\),
subtract the exact quadratic correction
\[
 2\delta_n=\varepsilon c_n/W_n(T)
       -\frac{(\varepsilon c_n/W_n(T))^2}
                   {(1+\sqrt{1+\varepsilon c_n/W_n(T)})^2}.
\]
The code collects the remaining linear terms as polynomials
in \(r-.90\), separated by parity to handle \(c^{n/2}\).
It checks the full rate band with 128 directed slabs.

| Formal family | Unconditional anchor \(s\) | Lower bound on deformed stability minus \(S_s(T)\) |
|---|---:|---:|
| RW1 | \(22/25\) | \(4\cdot10^{-7}\) |
| RW5, every \(\tau\in[7,8]\) | \(17/20\) | \(4\cdot10^{-8}\) |

Thus both families also violate a finite affine competitor
test at an already-proved lower anchor. The test on the
formal fields uses the exact calculation (DT5), while
(DT1)–(DT3) apply to ordinary partitions. The finite
examples and general test leave the large-dilation branch
for unknown actual maximizers open.
[Reweighted families and directed replay](THREE_CELL_RELAXED_DILATION_OBSTRUCTION.md) ·
[Unrestricted lower anchors](THREE_CELL_STRATIFIED_088_OVERLAP.md)
