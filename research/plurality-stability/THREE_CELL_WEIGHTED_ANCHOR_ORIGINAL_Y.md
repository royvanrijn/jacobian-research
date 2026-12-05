# Finite lower-anchor budgets for the original noncyclic spectral moment

Let \(f=1_A\) be an ordinary balanced planar three-partition, and let \(P\) denote simultaneous averaging over the cyclic permutations of labels and the corresponding rotations through \(120^\circ\). Write \(R=(I-P)f\), \(h=T_{\sqrt r}R\),
\[
 B=S_r(R)=\|h\|_2^2,\qquad
 Y=\sum_{n\ge1}n^2r^nW_n(R),\qquad S_r(u)=\langle u,T_ru\rangle.
\]
Use the centered dilation notation \(u^{(\lambda)}(x)=u(x/\lambda)\). This result bounds \(Y\) in the original Gaussian measure. Conditional jets in the finite lower-anchor identity use a different Gaussian measure. [Finite lower-anchor identity](THREE_CELL_FINITE_LOWER_ANCHOR_DILATION_CAP.md)

## Simultaneous weighted and unweighted identities

Fix physical variance \(a=\lambda^{-2}\) with \(1-r<a<1\). Put \(v_0=(a-(1-r))/r\) and \(s_0=rv_0/a\). For any anchor \(s\in[s_0,r)\), put \(q=1-(1-s)a\) and \(v=sa/q\). Let \(\widetilde a_n\) be the Hermite energies of \(h\) in \(N(0,v_0 I)\), with \(v_0\)-normalized polynomials. The exact conditional jet expansion (FLC1) gives
\[
 G_{\lambda}(s):=S_s(R^{(\lambda)})
   =\|T_{\sqrt q}R\|^2_{N(0,vI)}
   =\sum_{n\ge0}(s/s_0)^n\widetilde a_n.                       \tag{WJ1}
\]
Indeed \(1+(q-r)/(rv_0)=s/s_0\). The same sequence \((\widetilde a_n)\) works for every anchor at this fixed physical variance, so linear combinations may be tested coefficientwise. For example, an upper bound on a higher anchor and a lower bound on a lower anchor give an upper bound on their signed difference. Alternatively, the first identity works for each \(s<r<q<1\) on choosing \(a=(1-q)/(1-s)\), even if \(v_0\le0\).

For every tuple \((s,q,v)\) as above, set \(C=8/9\). The following estimate instead gives an unweighted energy:
\[
                  S_q(R)\le C\big(G_{\lambda}(s)/C\big)^v.          \tag{WJ2}
\]
To prove it, write \(R=\tfrac23(f-(Gf+G^2f)/2)\), where \(G\) is the cyclic action. The squared distance of two points in the probability triangle is at most \(2\). Thus \(|R|^2\le C\) pointwise, and \(|T_{\sqrt q}R|^2\le C\) by Jensen. The same proof allows any simplex-valued \(f\). The density \(W_v=dN(0,vI)/d\gamma=v^{-1}\exp(-(1-v)|x|^2/(2v))\) is radially decreasing since \(v<1\). For any \(k\) between zero and \(C\), the minimum of \(\int W_vk\,d\gamma\) at fixed \(\int k\,d\gamma=M\) is achieved when \(k=C\) on the outer tail of Gaussian mass \(M/C\). To see this, subtract that indicator times \(C\) and compare the integrand with its boundary weight times the subtraction. In the plane the weighted mass of this tail is exactly \((M/C)^{1/v}\). Apply the result to \(k=|T_{\sqrt q}R|^2\). The power in (WJ2) is exact for this radial bounded-function comparison.

If \(B>0\), the numbers \(\pi_n=r^nW_n(R)/B\) for \(n\ge1\) form a probability distribution, since each component of \(R\) has mean zero. Any finite measured budget \(G_{\lambda_j}(s_j)\le U_j\) with \(s_j<r<q_j<1\) gives
\[
 \mathbb E_\pi (q_j/r)^n
 \le M_j:=C(U_j/C)^{v_j}/B.                                    \tag{WJ3}
\]
Consequently any verified integer majorant
\[
 n^2\le \alpha+\beta n+
       \sum_j\eta_j\big((q_j/r)^n-1\big),\qquad n\ge1,\quad \eta_j\ge0,
\]
gives the joint upper bound
\[
 \frac YB\le\alpha+\beta\frac{rS'_r(R)}B
                  +\sum_j\eta_j(M_j-1).                          \tag{WJ4}
\]
The term depending on \(S'_r(R)\) can be bounded using a one-sided estimate with the appropriate sign. In a directed certificate the exponential majorants can use \(q_j/r_{\rm upper}\). A finite head and a monotonicity check certify the integer tail. If \(B=0\), then \(R=0\) by injectivity and \(Y=0\).

At an actual contact, one source of \(U_j\) is the proved lower-anchor optimum. Write \(F=Pf\). The pieces \(F^{(\lambda)}\) and \(R^{(\lambda)}\) are orthogonal for \(S_s\), since centered dilation commutes with the cyclic action. Recoloring the scaled partition to exact balance costs at most its label quota error in \(\ell^1\). Thus one can take
\[
 U_j=S_{s_j}(T)-S_{s_j}(F^{(\lambda_j)})
            +|\mathbb E_\gamma f^{(\lambda_j)}-p_*|_1
\]
whenever the simplex is optimal at \(s_j\). Stronger valid quota corrections or directly measured bounds may also be used. This observation supplies possible inputs for (WJ4) without assuming that those inputs are universally small.

## Directed conditional comparison on \([.90,.91]\)

Take \(s=.88\), \(q=.98\), so \(\lambda^2=6\) and \(v=22/147\). Suppose
\[
 B\ge .06,\qquad G_{\sqrt6}(.88)\le .00018 B.
\]
Then \(Y<210B\). The checker verifies \(n^2<120((.98/.91)^n-1)\) through degree \(60\). Beyond that, \(((.98/.91)^x-1)/x^2\) is increasing since \(x\log(.98/.91)>2\). Formula (WJ4) now gives \(Y/B<206.766\) using \(C=8/9\). The upper bound \(M_j\le(C/.06)^{1-v}(.00018)^v\) follows because \(1-v>0\).

The measured hypothesis is attained by an ordinary balanced assignment at \(r=.90\). In polar coordinates \(t=|x|^2/2\), use the simplex for \(t<8/5\) and \(T(3\theta)\) on the remaining circles. The outer assignment always has exactly equal circular widths and its cyclic average is \(p_*\). Thus \(R=1_{\{t\ge8/5\}}(T(3\theta)-p_*)\). For a general threshold \(t_0\) the positive polar kernel series is
\[
 S_r(R)=\frac{9(1-r^2)}{2\pi^2}
 \sum_{\substack{k\ge1,\ 3\nmid k\\j\ge0}}
 \frac{r^{3k+2j}\Gamma(1+(3k+2j)/2,t_0/(1-r^2))^2}
 {k^2j!(j+3k)!}.
\]
Indeed the only circular harmonics of \(R\) have \(|m|=3k\) for \(3\nmid k\), with total squared amplitude \(9/(4\pi^2k^2)\) for either sign of \(m\). Integration of each positive radial feature gives the upper incomplete Gamma factor. The uniform tail beyond degree \(N\) is bounded by \((2/3)(1+r)r^{N+1}\) using circular Parseval, Jensen, and the bound \(\Gamma(1+(3k+2j)/2)^2\le j!(j+3k)!\). Dilation changes \(t_0\) to \(6t_0\) in the upper anchor calculation. The checker gives \(B> .060103472\) and \(G_{\sqrt6}(.88)/B<.000164641\). The example establishes that the measured data occur for ordinary partitions. The conditional transfer leaves the unconditional optimality intervals unchanged.

## Obstruction to linear control by finitely many lower anchors

For any fixed finite set of lower anchors \(s_j<r\) with centered dilation factors \(\lambda_j\ge1\), no constant \(C_1<\infty\) makes
\[
        Y\le C_1\big(B+\sum_jG_{\lambda_j}(s_j)\big)
\]
valid for all ordinary balanced partitions. The same obstruction applies to fixed bounded translations of the windows. The example below concerns lower-anchor budgets alone and places no contact or winner restrictions.

First take the fractional partition
\[
 f_t=p_*+\alpha w(F_t-\mathbb E_\gamma F_t),\quad
 F_t(x)=e^{-|x-te_1|^2/(2\ell)}
\]
with \(\ell>0\), a nonzero centered label vector \(w\), and \(\alpha>0\) fixed sufficiently small for simplex membership. For \(0<q<1\),
\[
 \|T_{\sqrt q}F_t\|^2_{N(0,vI)}
 =
 \left(\frac{\ell}{\ell+1-q}\right)^2
 \frac{\ell+1-q}{\ell+1-q+2qv}
 \exp\!\left(-\frac{t^2}{\ell+1-q+2qv}\right).
\]
This follows by completing the square once for the OU smoothing and once for the weighted norm. At \(q=r,\ v=1\), the diagonal dominates the cross terms between the three rotated centers. For distinct centers at separation \(\sqrt3t\), the overlap exponent is
\[
 \frac{3}{4(\ell+1-r)}+\frac{1}{4(\ell+1+r)}
       >\frac1{\ell+1+r}.
\]
The squared mean decays with exponent \(1/(\ell+1)\), also strictly larger. The diagonal contribution of \((I-P)f_t\) retains a factor \(2/3\), since \(P\) is an orthogonal projection. It follows that \(B\sim c_r\exp(-t^2/(\ell+1+r))\) with \(c_r>0\). The identity \(Y=(r\,d/dr)^2B\) and the finite Gaussian formula give
\[
  Y/B\ \sim\  \frac{r^2t^4}{(\ell+1+r)^4}\longrightarrow\infty.
\]
Derivatives of the faster-decaying terms remain negligible.

For a centered lower anchor, set \(q_j=1-(1-s_j)/\lambda_j^2\) and \(v_j=s_j/(\lambda_j^2q_j)\). Since \(q_j\ge s_j\), one has \((2v_j-1)q_j=2s_j(1-q_j)/(1-s_j)-q_j\le s_j<r\). The displayed Gaussian formula and the triangle inequality therefore give \(G_{\lambda_j}(s_j)=o(B)\). Subtracting the mean does not change this conclusion. A fixed bounded translation of the averaging law changes the numerator in the Gaussian exponent from \(t^2\) to \(t^2+O(t)\). The strict gap between the quadratic exponents remains.

To obtain ordinary balanced partitions, approximate each fixed \(f_t\) by ordinary assignments matching its three masses in every cell of a refining Gaussian partition. Nonatomicity allows the exact cell masses, and conditional expectations imply weak \(L^2(\gamma)\) convergence. The multipliers \(r^n\) and \(n^2r^n\) tend to zero, so \(B\) and \(Y\) converge under this approximation. Each fixed weighted \(G_j\) converges by pointwise Mehler smoothing and bounded convergence. Choosing errors \(o(B)\) along a sequence \(t\to\infty\) retains \(Y/B\to\infty\) and all \(G_j/B\to0\) for ordinary balanced partitions. The obstruction identifies the loss of tail information in finite lower-anchor energy caps. Actual maximizer constraints or a nonlinear transfer such as (WJ2) are needed to get beyond this linear estimate.

## Replay

    .venv/bin/python -B research/plurality-stability/check_three_cell_weighted_anchor_original_Y.py

The checker encloses the integer majorant and the ordinary profile's positive polar series using Arb. It does not evaluate arbitrary measured budgets or solve the joint optimization in (WJ4).
