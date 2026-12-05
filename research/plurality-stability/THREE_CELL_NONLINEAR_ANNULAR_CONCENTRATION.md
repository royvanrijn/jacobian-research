# Quantitative concentration of exterior widths and angular poses

Let \(d=1-r^2\), \(h=\sqrt d\le1/20\), and use noise coordinate
\(x=|X|/\sqrt{2d}\) with Gaussian radial law
\(d\mu(x)=2d x e^{-dx^2}\,dx\).
Let \(A\) be a balanced ordinary planar partition with
\(S_r(A)\ge S_r(T)\). Suppose that all three circular widths are
at least \(1/4\) at almost every \(x>1\).
The central disk may contain arbitrary labels.
Write \(z(x)=p(dx^2)-(1,1,1)/3\) and
\[
           J_*=\int_0^8 x e^{-(x-1)_+^2}|z(x)|^2\,dx .
\]
Then
\[
              \int |z|^2\,d\mu
                    \le 240000 hJ_*+115d.                    \tag{CC1}
\]
There is also a quantitative angular conclusion. If
\(hJ_*\le10^{-24}\), the Gaussian mismatch from some regular
simplex, with the best label permutation allowed, is at most
\[
                    2\cdot10^{14}\sqrt{hJ_*}+40h .            \tag{CC2}
\]
These estimates use finite-rate comparisons and apply to arbitrary
angular fragmentation. The exterior width floor remains a
hypothesis.

## Integrating neighboring-cell propagation

Let \(I_j=[j/2,(j+1)/2)\),
\(\lambda_j=e^{-(1-r)(j+2)^2/2}\).
For a measurable map \(u\) into a metric space with distance
\(\Delta(x,y)\) between its values, set
\[
 E_\Delta=\sum_{j\ge15}\lambda_j\int_{I_j\times I_{j+1}}
       \Psi_j(x,y)\,dx\,dy,\qquad
 \Psi_j=\min(j^2\Delta(x,y)^2,j\Delta(x,y)).
\]
Assume that the distance is at most 2 everywhere. For an integer
\(1/h\le N\le 2/h\), sample \(\xi\) uniformly in \(I_N\).
We claim
\[
           \mathbb{E}_\xi\int\Delta(x,\xi)^2\,d\mu(x)
                  \le300h E_\Delta+229d.                     \tag{CC3}
\]
If the distance is at most \(1/2\) whenever both \(x,y>1\),
and at most \(\sqrt2\) everywhere, the bound is
\(150h E_\Delta+115d\).

To propagate from \(I_j\) to \(I_N\) for \(j\ne N\), sample
independent uniform points along the intervening cells. Split
the sum of step distances into the small steps
\(\Delta\le1/k\) on edge \(k\) and the large steps.
If \(m=\min(j,N)\), the small sum \(G\) and large sum \(B\)
satisfy
\[
 G^2\le\frac{1}{m-1}\sum_{\rm small}\Psi_k,\qquad
 B\le\frac{1}{m}\sum_{\rm large}\Psi_k .
\]
The end-to-end square is at most \(2G^2+4B\), by the triangle
inequality for \(B\le2\) and the diameter bound for \(B>2\).
Thus the expected end-to-end square is at most
\[
       \frac{16}{m-1}\sum_k\int_{I_k\times I_{k+1}}\Psi_k .
\]
The factor four from sampling is the reciprocal of the pair
cell area. If the exterior diameter is at most \(1/2\), use
\(2G^2+B\) and halve this estimate. For \(j=N\), use one
intermediate point in \(I_{N+1}\) and
\(\Delta^2\le2\Psi_N/N\) on that edge. The resulting bound is
\((32/N)\int_{I_N\times I_{N+1}}\Psi_N\), again halved for the
smaller exterior diameter.

Write \(K=\lceil 2\sqrt{\log(1/d)}/h\rceil\).
On \(15\le j<K\), the maximum-to-minimum ratio of Gaussian
radial density in \(I_j\) is at most 2, using
\((1+1/j)e^{d(2j+1)/4}\) as an upper bound. For \(k<K\),
\[
 \mu([ (k+1)/2,\infty))=e^{-d(k+1)^2/4}\le 2\lambda_k.
\]
Indeed the logarithm of the ratio is
\((1-r)^2(k+1)^2/4+(1-r)(2k+3)/2\).
With \(h\le1/20\), this is bounded by
\(d(\sqrt{\log(1/d)}+h)^2+2h\sqrt{\log(1/d)}+(5/2)d<\log2\).
The density-ratio bound follows from the same estimates.
For example \(h\sqrt{\log(1/d)}<1/8\) in this range by
monotonicity of \(d\log(1/d)\). Also
\(\lambda_k\ge1/5\) for \(k\le N+1\), since
\((1-r)(k+2)^2/2\le (2+3h)^2/[2(1+r)]<\log5\).

On \(N<j<K\), integrate the upper path bound over \(I_j\)
using twice its Gaussian mass against the uniform mean.
Then interchange the sums in \(j,k\) and use the Gaussian tail
bound just proved. This gives a contribution at most
\((64/(N-1))E_\Delta<68h E_\Delta\).
On \(15\le j<N\), interchange the sums and use
\[
 \sum_{j=15}^k\frac{\mu(I_j)}{j-1}
 \le\sum_{j=15}^k\frac{d(2j+1)}{4(j-1)}
 \le (5/8)dN\le (5/4)h .
\]
After the density ratio and the lower bound on \(\lambda_k\),
this contribution is at most \(200hE_\Delta\).
For \(j=N\), the single-cell route costs at most
\((320/N)\mu(I_N) E_\Delta\le164d E_\Delta\).
The omitted central and tail cells have combined Gaussian
mass at most \(229d/4\). Charge them by the global diameter.
Summing gives (CC3) and its smaller-diameter version.

Apply the latter to the widths. Their exterior diameter is
\(\sqrt2/4\), and the full simplex has diameter \(\sqrt2\).
Balance implies that the second moment about zero is at most
the second moment about any fixed anchor width defect.
The [exterior comparison (WX1)](THREE_CELL_NONLINEAR_WIDTH_EXCEPTIONS.md#arbitrary-center)
gives \(E_\Delta=E_{15}\le1600J_*\). This proves (CC1).

## Choosing a common angular anchor

For the angular coloring \(F_x\) at each radius, take
\(\Delta(x,y)=\|F_x-F_y\|_{L^1(\sigma_{\mathbb T};\ell^1)}\).
Its diameter is at most 2. On each pair
\(I_j\times I_{j+1}\), \(j\ge15\), put \(a=2rxy\) and
\(\sigma=a^{-1/2}\). Then \(a\ge1\) and the exact joint radial
density is bounded below by
\[
 \begin{split}
 W I_0(a)\,d\nu(t)d\nu(s)
 &=4dxy e^{-x^2-y^2}I_0(a)\,dx\,dy\\
 &\ge\frac{d j}{20}\lambda_j\,dx\,dy .
 \end{split}
\]
Here \(I_0(a)\ge e^{-1/2}e^a/(\pi\sqrt{1+a})\),
\(xy/\sqrt a\ge j/(2\sqrt2)\), and \(|x-y|\le1\).
Using \(\sqrt a\ge(2/3)j\) and the same bound before rounding
the constant \(e^{-3/2}/\pi\) to \(1/20\), the density times
\(B_\sigma(\Delta)\) is at least \(d\lambda_j\Psi_j/25\).
It follows from
[(CP5)](THREE_CELL_COHERENT_CAP_AND_RADIAL_ALIGNMENT.md#an-integrated-deficit-budget-for-competitive-partitions)
that
\[
                           E_\Delta\le 1.5\cdot10^{25}J_* .
\]

Consider the adjacent pairs \(I_j\times I_{j+1}\) over
\(\lceil1/h\rceil\le j<\lfloor2/h\rfloor\).
Their total area in \(dx\,dy\) is at least \(1/(8h)\).
Call a pair good if
\(\|p-q\|_\infty\le\kappa\sigma/16\) and
\(d_{\rm pair}(F_x,F_y)\le\kappa\sigma/16\), where
\(\kappa=10^{-6}\) and \(d_{\rm pair}\) is the common-pose
discrepancy in (CP1). Each bad pair costs at least
\(d\kappa^2/10^9\) per unit area in the sum of the negative
Taylor and actual angular debits. Indeed the radial density
is at least \(d j/100\) since \(\lambda_j\ge1/5\),
and \(j\sigma\ge1/2\).
A violation by the widths costs at least
\(\kappa^2\sigma/(24\cdot256)\) before multiplication by the
radial density. When the widths pass the test,
[(CP4)](THREE_CELL_COHERENT_CAP_AND_RADIAL_ALIGNMENT.md#a-saturated-penalty-for-the-same-angle-discrepancy)
charges at least \(\kappa^2\sigma/(7500\cdot256)\)
for violation by the pose. The entire debit is at most
\(24dJ_*\), as in (CP5). Hence less than one quarter of the
tested pair area can be bad when \(hJ_*\le10^{-24}\).

Average \(J(x)=\int\Delta(x,y)^2\,d\mu(y)\) over the
first endpoint of these pairs. Bound (CC3) holds for every
anchor cell in the tested region, so the average of \(J(x)\)
is at most \(300hE_\Delta+229d\).
There is a good pair whose first endpoint satisfies
\(J(x)\le 2(300hE_\Delta+229d)\), by Markov's inequality.
That endpoint has a consecutive arc coloring of its own
widths within label \(L^1\) distance \(\kappa h/8\):
on the tested cells \(\sigma\le3h/2\).
Its widths have \(\ell^1\) distance from the balanced vector
at most \(\int\Delta(x,y)\,d\mu(y)\le\sqrt{J(x)}\).
Changing the consecutive widths to equal widths at a fixed
pose costs at most \(5/3\) times that distance, as in (CP3).
The chosen balanced consecutive coloring therefore differs
from \(A\) by at most \(3\sqrt{J(x)}+h\) in label \(L^1\).
Gaussian label mismatch is half that quantity.
Substitution of the bound on \(E_\Delta\) proves (CC2).

## Retaining explicitly charged exceptions

For arbitrary competitive balanced partitions on the same rate
range, use the bad-radii set \(B\) from
[(WX2)](THREE_CELL_NONLINEAR_WIDTH_EXCEPTIONS.md#exceptions-at-arbitrary-radii).
Write
\[
 \Pi=\frac{22}{7}J_0+P_{\rm mix}+P_{\rm pair},\qquad
 b_{\rm out}=\mu(B\cap[15/2,\infty)).
\]
Then the same propagation gives
\[
                     \int |z|^2\,d\mu\le 30000h\Pi+115d.     \tag{CC4}
\]
Indeed \(E_{15}\le E_7\le100\Pi\), by (WX2). Use the general
path bound for the full width simplex, with its squared
global diameter two for the omitted central and tail cells.

For the angular metric, the positive Taylor pressure is at
most \(d[\Pi+(1/70-1/100)E_7]\le2d\Pi\). The debit comparison
leading to (CP5) applies to pairs with both endpoints good.
It bounds their contribution to \(E_\Delta\) by
\(1.2\cdot10^{24}\Pi\). For any pair with an endpoint in \(B\),
use \(\Psi_j\le2j\) and integrate the other coordinate over
its cell of length \(1/2\). For \(x\) in either \(I_j\) or
\(I_{j+1}\) we have \(j\lambda_j\le2x e^{-d x^2}\).
Summing over the two edge incidences of each cell therefore gives
\[
                    E_\Delta\le1.2\cdot10^{24}\Pi
                                      +2b_{\rm out}/d .
\]
In particular, when \(h\Pi\le10^{-23}\) and
\(b_{\rm out}\le1/1000\), the Gaussian mismatch from a simplex
is at most
\[
           10^{14}\sqrt{h\Pi}
                     +60\sqrt{b_{\rm out}/h}+40h .             \tag{CC5}
\]
To see this, in the tested adjacent pairs the Gaussian radial
density is at least \(h/4\), since their coordinates are between
\(1/(2h)\) and \(1/h+1/2\).
The fraction of pairs with a bad-width endpoint is at most
\(32 b_{\rm out}\), charging each endpoint at most once in
each of the two incidences and using total area at least
\(1/(8h)\). Among pairs with good widths, the failure of the
width-increment or pose test consumes at least
\(d\kappa^2/10^9\) per unit pair area. Its fraction is at most
\(16\cdot10^{21}h\Pi\), using the available pressure \(2d\Pi\).
The sum of these two fractions is less than one quarter.
The anchor selection and the width adjustment are then the
same as in (CC2). Substitute the last bound on \(E_\Delta\).
