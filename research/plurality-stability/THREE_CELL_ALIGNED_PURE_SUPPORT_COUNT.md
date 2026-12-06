# A uniform pure-support count for aligned-arc extremizers

On \([.892,.920]\), every balanced maximizing width law of the
[independently aligned-arc objective](THREE_CELL_ALIGNED_ARC_MAXIMIZERS.md)
has at most 330 positive radii up to physical radius 3 at which a
pure phase can enter or leave. In an explicit neighborhood of
radius \(2\cdot10^{-9}\) about zero, the pure set of radii is an
initial interval of a single label, or is empty. The proof gives
a general count at all \(r\in[.88,1)\) and on all bounded radius
intervals. Its local monotonicity radius can also be evaluated
from the actual first angular responses.

Use \(d=1-r^2\), \(\kappa=r^2/d\) and \(d\nu(S)=S e^{-S^2/2}\,dS\).
For a width law \(p\) let \(g_i\) be the indicator of its centered
arc of label \(i\) at each radius. Set \(v_i(z)=2T_rg_i(z,0)\),
using the integral kernel to extend this function to complex \(z\).
Given the three real prices \(\beta_i\) from (AR3), put
\[
 b_{ji}(z)=v_j(z)-v_i(-z)-\beta_j+\beta_i
                               \qquad (i\ne j).
\]
At a positive radius \(R\), the response is pure label \(i\)
exactly when \(b_{ji}(R)\le0\) for the other two labels. This
follows by testing the two simplex directions at its vertex
in the strictly concave pointwise comparison (AR3).

## A uniform response at the origin

Let \(M_i=\int p_i(1-p_i)d\nu\). The identity
\(p_i(1-p_i)\le\sum_{j\ne i} p_j(1-p_j)\) implies that at least
two labels have \(M_i\ge\sum_j M_j/4\). Since the regular
simplex has the constant-third width law, the
[mixing exclusion (RAR1)](THREE_CELL_RADIAL_AGREEMENT_ROTATION.md)
gives \(\sum_j M_j>17/200\) at any aligned-arc maximizer on
\([.88,1)\). More generally the same arguments below apply to
the six scalar functions for any width law with this mixing
and arbitrary prices.

For a label with \(M_i>17/800\), restrict to \(S\in[1/8,7/3]\).
The loss in \(M_i\) is at most one fourth times the radial
probability of the omitted intervals. Use \(\sin(\pi p_i)\ge
2p_i(1-p_i)\). Then
\[
 \int_{1/8}^{7/3}\sin(\pi p_i(S))\,d\nu(S)>\mu_0,\qquad
 \mu_0=2\left[\frac{17}{800}
   -\frac{1-e^{-1/128}+e^{-49/18}}4\right]>0.
\]
Gaussian differentiation at the origin gives
\[
 a_i:=v_i'(0)=\frac{2r}{\pi d^2}
       \int S e^{-\kappa S^2/2}\sin(\pi p_i(S))\,d\nu(S).
\]
The integrand is nonnegative, and \(S e^{-\kappa S^2/2}\) takes
its minimum on the restricted interval at one of its endpoints.
Each unordered pair contains one of the two well-mixed labels.
Thus every \(b_{ji}'(0)=a_i+a_j\) is strictly greater than
\[
 \alpha(r)=\frac{2r\mu_0}{\pi d^2}
    \min\left\{\tfrac18e^{-\kappa/128},\tfrac73e^{-49\kappa/18}\right\}.
                                                               \tag{PC1}
\]
On \([.892,.920]\) the directed check gives a common lower
\(\alpha_* = 5\cdot10^{-8}\), using the lower endpoint in
\(2r/(\pi d^2)\) and the upper endpoint in the exponential.

For real \(R\), the derivative of order two of \(b_{ji}\)
is at most \(2\kappa\mathbb E|Z^2-1|=8\kappa\phi(1)\) in
absolute value. Here \(Z\) is standard normal and the Gaussian
density is \(\phi\). This follows by applying the kernel derivative
to the contrast \(g_j(x)-g_i(-x)\in[-1,1]\). The last equality
uses \(\int_1^\infty(z^2-1)\phi(z)dz=\phi(1)\) and the zero
mean of \(Z^2-1\).
Consequently all \(b_{ji}\) increase strictly up to radius
\(\min_{i<j}(a_i+a_j)/(16\kappa\phi(1))\).
The inequalities defining each pure phase give an initial interval
on this range. Two distinct pure phases at positive radius would
contradict uniqueness in (AR3), so there is at most one such
initial interval in total. The directed uniform radius in the
opening statement uses (PC1).

## Count the candidate switch radii

For any complex \(z=x+iy\), the absolute Gaussian kernel at
mean \(rz\) is the real kernel at mean \(rx\) times
\(\exp(\kappa y^2/2)\). The kernel derivatives are locally
dominated by a Gaussian times an exponential linear in its real
integration variables, which proves holomorphic differentiation.
For the same contrast as above, this gives
\[
 |b_{ji}'(x+iy)|\le 2\sqrt\kappa(1+\sqrt\kappa |y|)
                      e^{\kappa y^2/2}.
\]
Indeed the derivative multiplier has absolute value at most
\(\sqrt\kappa(|Z|+\sqrt\kappa |y|)\) in the real Gaussian integral
and \(\mathbb E|Z|\le1\).

For \(L>0\), Jensen's formula for \(b_{ji}'\) on the circle
of radius \(\sqrt e\,L\) bounds the number of its zeros in
\(|z|\le L\), counted with multiplicity, by
\[
 N(r,L)\le
  2\log\frac{2\sqrt\kappa(1+\sqrt{e\kappa}\,L)}{\alpha(r)}
        +\frac{\kappa e}{2}L^2.                                 \tag{PC2}
\]
Each zero of modulus at most \(L\) charges at least \(1/2\) in
Jensen's sum. The mean of \((\operatorname{Im} z)^2\) on the
circle is \(e L^2/2\), giving the quadratic term.
A zero on the outer circle is handled by a limit of slightly
larger radii.

Rolle's theorem bounds the number of distinct real zeros of
\(b_{ji}\) in \([-L,L]\) by \(1+N(r,L)\).
Also \(b_{ij}(R)=-b_{ji}(-R)\). The zeros relevant to both
orders of a label pair at positive radii are therefore covered
by this one real interval. At any positive radius where all six
comparison functions are nonzero, every pure-status inequality
is constant in a neighborhood. After summing over three unordered
pairs, all positive pure switch radii are among at most
\(3(1+\lfloor N(r,L)\rfloor)\) points. This includes isolated
pure radii. For \([.892,.920]\) one can use the uniform
\(\alpha_*\) and the upper endpoint in \(\kappa\) in (PC2).
The directed bound on (PC2) for \(L=3\) is below 110.

The result makes the pure branch of (AR3) uniformly finite.
It does not bound switches between binary and ternary support or
give a global sign for the aligned-arc maximum.

[Directed constants](check_three_cell_aligned_pure_support_count.py).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_aligned_pure_support_count.py
~~~
