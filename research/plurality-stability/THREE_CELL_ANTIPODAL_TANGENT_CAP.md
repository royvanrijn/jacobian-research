# An antipodal head bound for zero-flux tangent contacts

For a measurable planar three-cell partition \(A\), let
\[
 m_i=\int_{A_i}x\,d\gamma_2(x),\qquad
 z_i=\int_{A_i}t(\cos(2\theta),\sin(2\theta))\,d\gamma_2(x),
 \qquad t=|x|^2/2.
\]
Write \(W_1=\sum_i|m_i|^2\), \(W=\sum_i|z_i|^2\), and
\(B=3/(2\pi)\). The two tests defining \(z_i\) are the orthonormal
harmonic quadratic Hermites \((x_1^2-x_2^2)/2\) and \(x_1x_2\).
Consequently
\[
 W_2=W+\tfrac14|d|^2,\qquad
 d_i=\int_{A_i}(2-|x|^2)\,d\gamma_2(x).
\]
In particular \(W_2=W\) when the ordinary dilation mass flux
vanishes. No geometric regularity is needed for the following
bound:
\[
 W\le B^2,\qquad
 \boxed{\quad
 \sqrt W+\frac{W_1}{18}
   \big(2\pi\sqrt W-\sqrt{18-8\pi^2 W}\big)\le B
 \quad\text{if } \frac{3}{2\pi^2}\le W\le B^2 .
 \quad}                                                     \tag{AHT1}
\]

To prove this, put \(R=\sqrt{2t}\) and write
\(a_i=t z_i\cdot(\cos(2\theta),\sin(2\theta))\) and
\(b_i=\lambda R\,m_i\cdot(\cos\theta,\sin\theta)\) with
\(\lambda\ge0\). Under \(x\mapsto -x\), the \(a_i\) remain even
and the \(b_i\) are odd. Pair the label at \(x\) with the label at
\(-x\). Their paired combined score, if those labels are \(i,j\),
satisfies
\[
 \frac{a_i+a_j+b_i-b_j}2
 \le \max_k a_k+\frac12(|b_i-b_j|-|a_i-a_j|)_+ .
\]
The case \(i=j\) incurs no correction. For \(i\ne j\) bound the
correction by the sum over unordered pairs. If \(U\) is uniform
on the circle, then
\(\Pr(|\cos U|\le v)=(2/\pi)\arcsin v\le v\)
for \(0\le v\le1\), by the chord bound for the convex arcsine.
For \(v\ge1\) the same inequality is immediate. Therefore for
\(A>0\), \(b\ge0\),
\[
 \mathbb E(b-A|\cos U|)_+
 =\int_0^b\Pr(A|\cos U|\le u)\,du\le b^2/(2A).
\]
Use \(A=t|z_i-z_j|\), \(b=\lambda R|m_i-m_j|\) and \(R^2=2t\).
The resulting correction does not depend on \(t>0\).
The angular expectation of the maximum of the centered three
scores \(z_i\cdot(\cos(2\theta),\sin(2\theta))\) is
\((2\pi)^{-1}\sum_{i<j}|z_i-z_j|\). Indeed symmetry under
reversing the direction converts the maximum into half the
range, and the range of three real numbers is half the sum of
their absolute pairwise differences. Using \(\mathbb E t=1\)
and centering of the \(z_i\) gives
\[
 W\le P_z/(2\pi)\le B\sqrt W,\qquad
 P_z=\sum_{i<j}|z_i-z_j|.
\]
If \(z_*=\min_{i<j}|z_i-z_j|>0\), the paired correction gives
\[
 W+\lambda W_1
 \le B\sqrt W+\frac{\lambda^2}{2}\sum_{i<j}
               \frac{|m_i-m_j|^2}{|z_i-z_j|}
 \le B\sqrt W+\frac{3\lambda^2W_1}{2z_*}.
\]
Here \(\sum_i m_i=0\). Taking \(\lambda=z_*/3\) yields
\(W+z_* W_1/6\le B\sqrt W\).

To eliminate \(z_*\), put \(x=z_*/\sqrt W\in[0,1]\) when
\(W>0\). The squared sum of the three pairwise distances is
\(3W\). Thus
\[
 p:=2\pi\sqrt W\le P_z/\sqrt W
       \le x+\sqrt{6-2x^2}.
\]
The last function increases on \([0,1]\), from \(\sqrt6\) to \(3\).
For \(p>\sqrt6\) this ensures \(z_*>0\) and solving gives
\(x\ge(p-\sqrt{18-2p^2})/3\).
Substitution gives (AHT1). At \(p=\sqrt6\) the extra term vanishes
so the base inequality suffices, including duplicated \(z_i\).

## A directed band consequence

Let \(T\) denote the regular three-sector simplex and
\(C_r=S_r(T)-1/3\), \(m_r=rS'_r(T)\). At a right contact,
\(S_r(A)=S_r(T)\) and \(S'_r(A)\le S'_r(T)\), so the coefficient
\(3-n\) of each degree \(n\ge3\) is nonpositive in the expansion
giving
\[
 2r W_1+r^2 W_2\ge 3C_r-m_r .
\]
This also holds at a tangential left contact because its slope
defect is zero. When \(d=0\), \(W_2=W\le B^2\), and therefore
\(W_1\ge(3C_r-m_r-r^2 B^2)/(2r)\). In the range of (AHT1) the
coefficient of \(W_1\) and the function \(\sqrt W\) are increasing
in \(W\). An interval check at \(W=27/125\), on 1024 equal
correlation slabs covering \([.90,.91]\), contradicts (AHT1)
using the lower bound for \(W_1\). This proves \(W_2<27/125\)
for every such contact with zero radial mass flux.

For a zero-flux tangential contact with accumulating optimal
anchors, the [mixed shape–rate condition (FA3)](THREE_CELL_FINITE_ANCHOR_DILATION.md)
gives \(8{\cal A}_b\le(1-r^2)D''_r\).
Since \(n(n-1)\ge3n-3-\mathbf1_{n=2}\) for all integers \(n\ge1\),
tangency gives
\[
 r^2 S''_r(A)\ge3m_r-3C_r-r^2 W_2.
\]
The cap then follows throughout the band:
\[
 {\cal A}_b
 \le \frac{1-r^2}{8r^2}
       \big[r^2 S''_r(T)-3m_r+3C_r+r^2 W_2\big]
 < \frac{12}{125}.                                          \tag{AHT2}
\]
The checker uses the exact simplex correlation formula with
directed Arb arithmetic on the same full slab cover. This
improves (FA4) on the same hypotheses. The resulting cap is
above the conical-entry cap and does not establish a new
simplex-optimal correlation interval.

[Directed replay](check_three_cell_antipodal_tangent_cap.py)
