# Two cells cannot both approach halfspaces at the noise scale

**TH1.** Let \(A\) be a measurable partition of standard Gaussian space
\(\mathbb R^d\), \(d\ge2\), into three cells of mass \(1/3\). Suppose
\(.9335\le r<1\) and \(S_r(A)\ge S_r(T)\), where \(T\) is the centered
regular tripod extended in the unused coordinates. Write
\(h=\sqrt{1-r^2}\) and \(\theta=\arccos r\). For any distinct labels
\(i,j\) and any two halfspaces \(H_i,H_j\) of mass \(1/3\),
\[
 \delta=\gamma_d(A_i\triangle H_i)+\gamma_d(A_j\triangle H_j)
     >\frac{.055}{\pi}\theta>.010h .
\]
In particular this excludes total error at most \(.005h\).
The estimate uses only the stability comparison with \(T\). The two
halfspaces may have arbitrary relative orientation.

## Transitions between the two cells

Let \(X,Y\) be jointly standard Gaussian vectors with cross-covariance
\(rI_d\). Write \(H_\ell=\{x:n_\ell\cdot x\ge a\}\) for unit normals,
\(a=\Phi^{-1}(2/3)\), and \(c=n_i\cdot n_j\). For \(-1\le s\le1\)
let \(Z(s)\) be the probability that two standard normal variables of
correlation \(s\) both exceed \(a\). This function is continuous even
at the endpoints, by representing the second variable as
\(sG+\sqrt{1-s^2}G'\) for independent standard normals \(G,G'\).

The scalar quantile satisfies \(.43<a<.431\). Indeed, putting
\(B(x)=x-x^3/6+x^5/40\), the alternating expansion bounds
\(\int_0^x e^{-t^2/2}\,dt\) between \(B(x)-x^7/336\) and \(B(x)\)
for \(0\le x\le1\). Direct substitution gives
\[
 B(.43)<.4175<\sqrt{2\pi}/6<.418<B(.431)-.431^7/336
\]
using \(3.14<\pi<22/7\).

For \(-1<s<1\) the bivariate density \(p_s(x,y)\) satisfies
\(\partial_s p_s=\partial_x\partial_y p_s\) by differentiation.
On compact interior correlation intervals the derivatives are dominated
by a polynomial times a decaying Gaussian. Integrating over the upper
quadrant with corner \((a,a)\) gives
\[
 Z'(s)=p_s(a,a)=\frac{e^{-a^2/(1+s)}}{2\pi\sqrt{1-s^2}} .
\]
For \(s\le0\) in this interval, put \(u=1+s\). Then
\(-u\log u\le1/e<2(.43)^2<2a^2\), so
\(e^{-2a^2/u}\le u\le1-s^2\). Thus \(Z'(s)\le1/(2\pi)\)
on the negative side. For \(c\ge0\), monotonicity gives \(Z(rc)\le Z(c)\).
For \(c<0\), integrate the derivative bound over length at most \(1-r\).
In both cases
\[
 Z(rc)\le Z(c)+(1-r)/(2\pi).
\]

Each one-sided error \(H_\ell\setminus A_\ell\) or
\(A_\ell\setminus H_\ell\) has half the corresponding symmetric
difference mass. Disjointness gives \(Z(c)=\gamma_d(H_i\cap H_j)
\le\delta/2\). Replacing the two noisy events by their halfspaces
costs at most another \(\delta/2\), by the two Gaussian marginals.
Consequently
\[
 C=\Pr(X\in A_i,Y\in A_j)\le Z(rc)+\delta/2
                \le\delta+(1-r)/(2\pi).
\]

## Counting each disagreement once

Put \(F_\ell=\Pr(1_{A_\ell}(X)\ne1_{A_\ell}(Y))\).
[Borell's inequality, Mossel–Neeman, Theorem 1.1](https://arxiv.org/pdf/1210.4126)
applied with the same set in both slots gives
\[
 F_\ell\ge 2[Z(1)-Z(r)]
   =\frac1\pi\int_0^\theta e^{-a^2/(1+\cos t)}\,dt
   >.90\,\theta/\pi .
\]
The equality follows from \(Z'\) by \(s=\cos t\), and
\(.431^2/(1+.9335)<.1\) gives the strict bound.
For the tripod,
\(1-S_r(T)\le3\theta/(2\pi)\). A change of sector crosses a ray
on the shorter angular arc between the projected observations. A line
through the origin separates the observations with probability
\(\theta/\pi\) by rotational symmetry of the two independent normals
in the correlation representation. Its two rays share that probability
equally by central symmetry. These are the binary and tripod estimates
in [ILC3](THREE_CELL_INTERNAL_CUT.md#a-uniform-margin-from-two-scalar-endpoints).

The sum \(F_i+F_j\) counts transitions between \(i,j\) twice and all
other label changes once. The two orders have equal probability \(C\).
Since \(\cos(.38)\le1-.38^2/2+.38^4/24<.9335\), we have
\(1-r\le\theta^2/2<.19\theta\). Therefore
\[
 \frac{1.5\theta}{\pi}\ge1-S_r(T)\ge1-S_r(A)
   =F_i+F_j-2C>\frac{(1.80-.19)\theta}{\pi}-2\delta .
\]
Rearranging and using \(h=\sin\theta\le\theta\) proves TH1.
