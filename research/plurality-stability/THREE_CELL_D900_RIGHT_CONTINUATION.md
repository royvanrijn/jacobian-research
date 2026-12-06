# Right continuation of the .892 width comparison

The complete D900 inner and exterior reserves at \(r_0=223/250\)
give strict loss for every nonconstant balanced width law throughout
\[
 [r_0,r_0+1/50\,000\,000]=[.892,.89200002].
 \tag{RC1}
\]
The continuation holds for the independently centered arcs. Circular
rearrangement therefore proves the ordinary Gaussian inequality. Dimension
reduction and the same strict angular equality argument as at .892
give uniqueness up to the simplex orbit.

## Relative derivative at the simplex

Fix ordinary balance and let \(B_r\) denote the sum of the three
independently centered arc stabilities for this width law. Write \(T_r\)
for simplex stability, \(z_i(t)=p_i(t)-1/3\), \(t=|x|^2/2\),
\(d\nu(t)=e^{-t}dt\), and \(w(t)=\min(1,\sqrt t)\).
Throughout \([.892,.893]\),
\[
 (B_r-T_r)'\le 1000 \int w|z|^2\,d\nu .
 \tag{RC2}
\]
To see this, put \(e_i=f_i-g_i\) for the difference between centered
arc and simplex indicators as in (UC2). The cross term is the negative
simplex score regret, given by (UC3) with the factor \(u\) removed.
The halfplane score there is
\(\Phi(-A\sin(\theta-\pi/3))\) for \(A=r|x|/\sqrt{1-r^2}\).
The derivative in \(r\) of its regret is nonnegative. The sign of
\(\sin(\theta-\pi/3)\) is the same as the orientation in (UC3).
Write \(c_\pm=\cos(\theta\mp\pi/3)\). The remaining angular score
derivative has, up to sign, terms of the form
\[
 A c_\pm\phi(A\sqrt{1-c_\pm^2})\Phi(\mp A c_\pm).
\]
On \(0\le\theta\le\pi\), when the argument of \(\Phi\) is positive,
\(1-c_\pm^2\ge3/4\). When it is nonpositive, use
\(\Phi(-a)\le e^{-a^2/2}/2\) for \(a\ge0\). Omitting the outer factor
\(|c_\pm|\le1\), the absolute \(A\)-derivative is bounded by
\[
 g(A)=\phi(0)(1+A^2)e^{-3A^2/8}
                 +\phi(0)^2 A e^{-A^2/2}.
\]
Since \(A'=|x|/(1-r^2)^{3/2}\), the two terms together contribute
at most \(80w(t)\) to the absolute angular derivative of the score's
\(r\)-derivative. For \(t\le1\), use \(|x|=\sqrt2\,w(t)\) and
the maxima of each term in \(g\). For \(t\ge1\), use
\(|x|\le A\) and the corresponding maxima in \(Ag\).
The angular Taylor triangle in (UC3) gives a gain derivative
of at most \(80\pi\int w|z|^2\,d\nu\).

For the quadratic term the nonnegative Hermite weights give
\(\partial_r\sum_i\langle e_i,T_re_i\rangle
\le16\sum_i\langle e_i,T_se_i\rangle\) with \(s=.92\).
Indeed \(nr^{n-1}\le s^n/(e\,r\log(s/r))<16s^n\) for \(n\ge1\).
Each circle has \(\int |e_i|\,d\sigma=|z_i|\).
After taking the maximum over the angular difference, the radial
kernel in absolute values is
\[
 K_s(t,v)=d^{-1}\exp\left(-\frac{s^2(t+v)-2s\sqrt{tv}}d\right),
 \qquad d=1-s^2 .
\]
The weighted Schur test uses \(K_s/\sqrt{w(t)w(v)}\) and the
positive function \(e^{t/2}/\sqrt{w(t)}\) on \(\nu\). Its row
ratio is bounded by
\[
 \int K_s(t,v)\frac{e^{(v-t)/2}}{w(v)}\,d\nu(v)
 \le \frac2d e^{-D t}
       \left[\sqrt{\frac\pi H}(1+F)+\frac1H\right],
 \qquad
 H=\frac{1-d/2}{d},\quad D=\frac{d}{4(1-d/2)},\quad
 F=\frac{s\sqrt t}{1-d/2}\le\sqrt t .
\]
Indeed set \(y=\sqrt v\), complete the square at \(F\), and bound
\(y/w(y^2)\le1+y\le1+F+|y-F|\). The full-line Gaussian integrals
give the displayed result. Its supremum is less than 36, using
\(\sup_{t\ge0}\sqrt t\,e^{-Dt}=1/\sqrt{2De}\).
The quadratic derivative costs at most \(16\cdot36\int
w|z|^2\,d\nu\). This proves (RC2). The estimates use the whole
width range, including arcs that wrap past the other reference rays.

An absolute bound is also useful. Ordinary balance gives
\(\sum_{n\ge1}W_n(f)=2/3\) for the centered arc indicators even
if the distinct labels' arcs overlap. Thus
\[
 (B_r-T_r)'
 \le \frac{2}{3e\,r\log(1/r)}-T'_r <2
 \qquad (.892\le r\le .893).
 \tag{RC3}
\]
Here \(r\log(1/r)\) is decreasing on this slab and \(T'_r\) has the
exact formula used by the directed Hermite chord.

## Endpoint reserves and the complete join

Keep the same D900 coordinate \(b=|\beta|\). For \(b\le .006\),
the .892 inner certificate gives \(B_{r_0}-T_{r_0}\le-.0094b^2\).
The independent angular row bound at .892 gives
\[
 B_{r_0}-T_{r_0}\le -(1-.90367763)\int D_{.888}|z|^2\,d\nu+.64b^2 .
\]
The step row satisfies \(D_{.888}\ge w/5\). On its origin piece
divide out \(\sqrt t\). On the other pieces use the value of \(w\)
at the upper endpoint. Combine \(99/100\) of the inner reserve
with \(1/100\) of the row bound. The \(b^2\) term is nonpositive
and the remaining relative reserve exceeds \(1000(r-r_0)\int
w|z|^2\,d\nu\) at every rate in (RC1), for nonconstant widths.
This pays (RC2), including when \(b=0\).

On \(.006\le b\le .0259\), refine the width and ordered-angle cuts
by all endpoints of the .892 inner bank. The minimum absolute
reserve exceeds \(5\cdot10^{-8}\), using the lower endpoint
squared on each cell with its best covering relative reserve.
For \(b\ge .0259\), the complete exterior tree at .892 gives
an absolute reserve exceeding \(5\cdot10^{-7}\). Replay the
right bank alone and evaluate it on each triangle's exterior
vertices and exact edge-root boxes, just as in the original
exterior proof. Use the fixed disk norm on root boxes. The
quadratic price is convex. Through any point in the clipped
triangle, take the line perpendicular to its moment vector.
This line remains outside the open disk. Its segment in the
triangle has endpoints on triangle edges, where convexity on
the outside intervals reduces the maximum to vertices and
circle intersections.
Every triangle inside the disk belongs to the inner domain.
The absolute derivative charge from (RC3) is at most \(4\cdot10^{-8}\)
throughout (RC1). Thus all width laws are covered without
refitting a price.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_right_continuation.py --workers 7

The checker replays only the .892 exterior quadratures for the
new exterior endpoint reserve. The .892 inner quadratures are
the premises of the original inner theorem.

[Aligned-arc comparison and equality](THREE_CELL_RADIAL_ANGULAR_PRICES.md)
· [Relative score regret (UC2)–(UC4)](THREE_CELL_D900_RELATIVE_NOISE_CHORD.md)
· [Complete inner .892 comparison](THREE_CELL_D900_PARTIAL_INNER_0892.md)
· [Complete exterior .892 comparison](THREE_CELL_D900_EXTERIOR_0892.md)
· [Directed replay](check_three_cell_d900_right_continuation.py)
