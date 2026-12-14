# Exact product factorization for the centered compact pinning step

The reduction below is completed by
[matched tangential weights](THREE_CELL_MATCHED_TANGENTIAL_WEIGHTS.md).
There FP4 holds with \(c=1.6\cdot10^{-8}\) for \(Q\ge1\) and
\((1-r)\max(1,Q/b)^2/r\le10^{-9}\). A separate small-disk estimate
extends strict compact comparison to the whole band \([.892,1)\)
at physical radius \(4\cdot10^{-5}\).

Use the centered reference tripod \(T\) in the planar noise
coordinates, \(e=\sqrt{2(1-r)}\), \(\eta=e^2/(1+r)\),
\(b^2=(1+r)/(2r)\), and \(w(x)=e^{-\eta|x|^2/2}\).
Let \(d=1_A-1_T\) be compactly supported in the noise
ball \(B_Q\). Write \(G_b\) for the centered Gaussian kernel
with covariance \(b^2I\), and set
\[
  \mathcal L_b(v)=-\langle v,G_b*1_T\rangle,\qquad
  \mathcal Q_b(v)=\langle v,G_b*v\rangle .
\]
The exact Gaussian deficit, apart from the positive factor
\(e^2/(2\pi r)\), is
\[
      -2\langle wd,G_b*(w1_T)\rangle-\mathcal Q_b(wd).         \tag{FP1}
\]
Indeed the midpoint weight can be factored exactly:
\[
  G_1(x-y)e^{-\eta|(x+y)/2|^2}
       =b^2 w(x)w(y)G_b(x-y).
\]
No truncation or expansion in the Gaussian radial weight is
needed for this identity.

For \(x\) in reference sector \(i\), let
\(F_{ij,b}(x)=G_b*(1_{T_i}-1_{T_j})(x)\).
For \(0<u\le1\),
\[
                   F_{ij,b}(ux)\ge u^4 F_{ij,b}(x).           \tag{FP2}
\]
Pair source points in sector \(i\) with reflection in the
reference \(i,j\) line. The points \(x\) and \(y\in T_i\)
are on the same side of this line, so
\(|x-y|^2\le |x-R_{ij}y|^2\).
A change of variables by \(u\) contributes \(u^2\) to
the positive difference of Gaussians, and
\[
 e^{-u^2a}-e^{-u^2b}
    =u^2\int_a^b e^{-u^2t}\,dt
    \ge u^2(e^{-a}-e^{-b})\qquad (0\le a\le b)
\]
contributes the other \(u^2\). The cone and reflection
are unchanged by the scaling.

Completing the Gaussian square gives the exact
conical score
\[
    G_b*(w(1_{T_i}-1_{T_j}))(x)
       =r e^{-\eta r|x|^2/2}F_{ij,b}(\sqrt r\,x).
\]
Here the completed relative variance is \(r\), since
\((1+\eta b^2)^{-1}=r\). Combining this with (FP2) and
\(e^{-\eta r|x|^2/2}\ge w(x)\) gives the lower bound on
(FP1)
\[
                     2r^3\mathcal L_b(w^2d)
                                      -\mathcal Q_b(wd).      \tag{FP3}
\]
Thus the explicit threshold for a compact centered defect now
reduces to a square-weight relative Euclidean comparison. For
example a universal estimate
\[
  \mathcal Q_b(wd)\le
          \left(2-\frac{c}{Q^2}\right)\mathcal L_b(w^2d)        \tag{FP4}
\]
on the needed compact class would allow \(eQ\) to be an absolute
small physical radius: \(2r^3\ge2-3e^2\).
It would remove the shrinking physical launch radius from the
thin-exterior implication, though the thin exterior would
still have to be established for arbitrary maximizers.

The available unweighted Euclidean pinning comparison controls
each layer \(d\,1_{\{w^2\ge t\}}\) and therefore controls exactly
the desired linear term after integrating in \(t\). Its integrated
quadratic kernel, however, has weight
\(\min(w(x)^2,w(y)^2)\), not \(w(x)w(y)\).
The difference is
\[
  \min(w(x),w(y))\,|w(x)-w(y)|\,G_b(x-y).
\]
In the quadratic form this is multiplied by \(d(x)\cdot d(y)\),
with neither a fixed sign nor a second-order pointwise bound
in the weight difference. The matched comparison estimates this error after
separating the three tangential contributions. In particular (FP4) does not follow from the
unweighted pinning estimates and a layer argument alone.

[Unweighted pinned Euclidean comparison](EUCLIDEAN_THREE_CELL_JUNCTION.md)
· [Weighted launch comparison](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md)
