# A nonlinear exterior comparison at the noise scale

Fix \(9/10\le r<1\), put \(d=1-r^2\), and use the noise
coordinate \(x=\sqrt{t/d}=|X|/\sqrt{2d}\) for the radial variable
\(t=|X|^2/2\). For any balanced planar three-cell partition,
write \(z(x)=p(dx^2)-(1,1,1)/3\) for the circular width defect.
Assume every width is at least \(1/4\) almost everywhere.
Put
\[
 \begin{split}
 J_0&=\int_0^4 x e^{-x^2}|z(x)|^2\,dx,\\
 I_j&=[j/2,(j+1)/2),\qquad
 \lambda_j=\exp\left(-\frac{(1-r)(j+2)^2}{2}\right),\\
 E_{\rm out}&=\sum_{j=7}^\infty\lambda_j
   \int_{I_j\times I_{j+1}}
    \min\big(j^2|z(x)-z(y)|^2,\ j|z(x)-z(y)|\big)\,dx\,dy.
 \end{split}
\]
Then the exact independently aligned-arc stability excess
\(X_r^{\rm arc}\) satisfies
\[
   S_r(A)-S_r(T)\le X_r^{\rm arc}
   \le d\left[\frac{22}{7}J_0-\frac{E_{\rm out}}{100}\right].
                                                               \tag{NW1}
\]
In particular \(J_0\le E_{\rm out}/350\) suffices for strict
simplex optimality, except for regular simplexes. The widths
may vary with arbitrary amplitude up to the stated floor
outside the noise-scale core, including discontinuities.
This includes the case of exact one-third widths inside
\(|X|\le4\sqrt{2d}\) and arbitrary widths above the floor
outside. The angular sets need not be consecutive arcs.

The factor \(d\) and fixed radius in the noise coordinate are
uniform as \(r\uparrow1\). This is a sufficient radius-and-energy
condition; a bound of this kind on arbitrary actual maximizers
has not been established.

## Retain the exact negative Taylor factor

Use \(a=2rxy\) in the noise variables. In the exact Taylor
identity for the aligned arcs, each positive factor is at most
one: \(p_i+q_i\) and \(2/3\) lie in \([1/2,1]\), where the
cosine of \(\pi\) times the argument is nonpositive.
The labelwise negative factor for the actual width difference
\(v\) is
\[
 M_v(a)=\int_0^1 2(1-u)e^{a\cos(\pi v u)}\,du.
\]
Restrict to \(0\le u\le\min(1/2,1/(\pi\sqrt a\,v))\),
with the second restriction omitted when \(av=0\). There
\(2(1-u)\ge1\) and \(\cos(\pi vu)\ge1-(\pi vu)^2/2\).
Consequently
\[
 M_v(a)\ge
 \frac{e^{-1/2}}{\pi}\,e^a\min(1,1/(\sqrt a\,v))
 \ge \frac16 e^a\min(1,1/(\sqrt a\,v)).
\]
For \(D=|z(x)-z(y)|\), sum \(v^2 M_v\) over labels and
use \(v\le D\). This gives a negative debit of at least
\((e^a/6)\min(D^2,D/\sqrt a)\).
The scaled joint radial factor before the angular exponential
is \(4d xy e^{-x^2-y^2}\,dx\,dy\), including the two radial
measures. Cancel its four against the Taylor coefficient
\(1/4\). Since \(|z(x)+z(y)|^2\le2(|z(x)|^2+|z(y)|^2)\),
the positive term divided by \(d\) is at most
\(2\int_0^\infty x e^{-x^2}|z(x)|^2\,dx\).

For \(x\in I_j,y\in I_{j+1}\) one has \(|x-y|\le1\),
\(j^2/4\le xy\le(j+2)^2/4\), and
\(xy/\sqrt{a}\ge j/(2\sqrt2)\). Thus the negative term
divided by \(d\), even using just these ordered pairs, is at
least \((24e)^{-1} E_{\rm out} > E_{\rm out}/70\).
Here
\(e^{-x^2-y^2+a}=e^{-(x-y)^2-2(1-r)xy}\).
The scalar bound \(e^{-1/2}/\pi>1/6\) and \(24e<70\)
follow from the elementary bounds \(e<2.8\) and \(\pi<22/7\).

## Propagate the reflection bound through the half-unit cells

The width floor makes the diameter of the permitted width
triangle \(\sqrt{2}/4<1/2\). Sample points independently and
uniformly from \(I_7,I_8,\ldots,I_j\). Write \(D_k\) for the
width difference between the samples on edge \(k,k+1\), and
\(\Psi_k=\min(k^2D_k^2,k D_k)\). Split the chain sum into the
small increments \(D_k\le1/k\) and the large ones. Their
respective sums \(G,B\) satisfy
\[
 G^2\le \frac16\sum_{\rm small}\Psi_k,\qquad
 B\le\frac17\sum_{\rm large}\Psi_k,
\]
by Cauchy–Schwarz and
\(\sum_{k\ge7}1/k^2\le1/6\).
The end-to-end difference is at most \(G+B\) and at most
\(1/2\). Its square is at most \(2G^2+B\): for \(B\le1/2\)
use \((G+B)^2\le 2G^2+2B^2\), and for \(B>1/2\) use the
diameter bound. It is consequently at most
\(\frac13\sum_{k=7}^{j-1}\Psi_k\).
Each cell pair has normalization four when averaging, and
\(\lambda_k\ge \exp(-(1-r)(j+1)^2/2)\) for \(k<j\).
Consequently, for the two endpoint samples \(\xi\in I_7\)
and \(X_j\in I_j\),
\[
 \mathbb E|z(X_j)-z(\xi)|^2\le
 \frac43 \exp((1-r)(j+1)^2/2)E_{\rm out}.
\]
This holds for all \(j\ge8\). The intermediate samples
disappear from its left side.

For \(x\ge4\), use
\(|z(x)|^2\le2\mathbb E_\xi|z(\xi)|^2+
2\mathbb E_\xi|z(x)-z(\xi)|^2\).
The first contribution to the integral with weight
\(x e^{-x^2}\) is
\(2e^{-16}\int_{I_7}|z|^2\le (4/7)J_0\).
For the second, on \(I_j\), \(j\ge8\), the maximum of
\(x e^{-x^2}\) is \((j/2)e^{-j^2/4}\). Using the length
\(1/2\) of each cell and the displayed chain estimate
bounds the contribution by
\[
 \frac43 E_{\rm out}
    \sum_{j\ge8} (j/2)e^{-j^2/4+(1-r)(j+1)^2/2}
 \le \frac43 E_{\rm out}
    \sum_{j\ge8} (j/2)e^{-3j^2/20}.
\]
The last step uses \(1-r\le1/10\) and \((j+1)^2\le2j^2\).
Since \(u\mapsto(u/2)e^{-3u^2/20}\) decreases for \(u\ge7\),
the sum is at most its integral from seven to infinity,
\((5/3)e^{-147/20}\). The positive Taylor term divided
by \(d\) is therefore at most
\[
      (22/7)J_0+(40/9)e^{-147/20}E_{\rm out}.
\]
Since \(e^{147/20}>1100\), the last coefficient is less than
\(1/70-1/100\). For example \(e^{147/20}>(27/10)^7(1+7/20)\)
gives the claimed bound directly. Subtract the negative
debit to prove (NW1).

If \(E_{\rm out}>0\) and \(J_0\le E_{\rm out}/350\) then
the right side of (NW1) is strictly negative. If
\(E_{\rm out}=J_0=0\), every neighboring cell pair has
the same widths almost everywhere, and \(I_7\) has
exactly one-third widths. This implies \(z=0\) everywhere
up to a null set. The usual [equal-width equality
argument](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#the-comparison-under-equal-circular-masses)
then requires regular simplex sectors sharing a common pose.

[Exact paired-arc width Taylor identity](THREE_CELL_EXACT_ALIGNED_HESSIAN.md)
· [Neighboring-cell propagation for exterior poses](THREE_CELL_NEAR_ONE_COMMON_POLAR_HARDY.md)
· [Failure of negative curvature frozen at a fixed width cap](THREE_CELL_FIXED_WIDTH_CURVATURE_NEAR_ONE_OBSTRUCTION.md)


## From the exterior energy to ordinary width variance

The same nonlinear exterior energy gives a quantitative
width comparison near one even for profiles with missing labels
in the noise-scale core. Put \(\sigma=\sqrt d\le1/10\) and use
\(x=\sqrt{t/d}\) as above. Write
\[
 V=\int |z|^2\,d\nu,\qquad M=\operatorname*{ess\,sup}|z|.
\]
For every ordinary-balanced width law,
\[
                 V\le250\sigma E_{\rm out}+27d.                \tag{NW2}
\]
If all widths are at least \(1/4\), the stronger bound is
\(V\le200\sigma E_{\rm out}+2d\).
These estimates do not require a smooth width profile.

In particular, suppose all widths are at least \(b>0\) on
\(x\ge R\), with no floor inside \(x<R\). Set
\(a_b=1-r^2\cos^2(\pi b)\). Every ordinary realization then satisfies
\[
 S_r(T)-S_r(A)
 \ \ge\ \frac{\sqrt d}{17500}\,(V-27d)
   - dM^2\left(\frac{1+\pi}{a_b^{3/2}}+2\sqrt\pi\,R^3\right).
                                                                 \tag{NW3}
\]
This covers arbitrary angular fragmentation and arbitrary missing
labels inside the noise-scale core. If \(S_r(A)\ge S_r(T)\),
it gives uniform variance convergence whenever
\(\sqrt d\,(b^{-3}+R^3)\to0\), using
\(M^2\le2/3\) and \(a_b\ge4b^2\). For the simpler global floor
\(1/4\), combine (NW1) and (NW2) to get \(V\le1320\sqrt d\)
whenever \(S_r(A)\ge S_r(T)\). Thus every profile with that floor
and \(V\ge1/1000\) is strictly suboptimal for
\(r\ge1-10^{-13}\). The floor or the corresponding core hypothesis
must still be obtained to deduce an entry result for arbitrary
maximizers.

### A weighted chain comparison

The radial probability in \(x\) is \(2dx e^{-dx^2}\,dx\).
Use the half-unit cells \(I_j\), anchor at \(K=\lceil2/\sigma\rceil\),
and retain \(7\le j\le N=\lfloor1/d\rfloor\). Give cell \(j\) the
upper weight
\[
 \mu_j=\frac d2(j+1)e^{-dj^2/4}.
\]
It dominates its radial probability density multiplied by
the cell length. It is also at most twice its true radial mass:
using the lower density \(dj e^{-d(j+1)^2/4}\) reduces the ratio
to \((j+1)e^{d(2j+1)/4}/j\), which is at most
\((8/7)e^{.5025}<2\).

Sample independently and uniformly in each retained cell.
For neighboring samples write \(D_j=|z_j-z_{j+1}|\), where \(z_j\)
is the sampled width defect in \(I_j\), and
\(\Psi_j=\min(j^2D_j^2,jD_j)\). Along a path from the anchor, let
\(G\) be the vector sum of increments with \(jD_j\le1\) and \(B\)
the sum of lengths of the other increments. The squared
end-to-end defect is at most \(2|G|^2+4B\), since the width diameter
is at most \(\sqrt2\). For \(B\le2\) use the ordinary squared
triangle bound. For \(B>2\) use the diameter directly. Under the
floor \(1/4\), the diameter is at most \(\sqrt2/4\), so use
\(2|G|^2+B\) by the same reasoning with split at \(B=1/2\).

For the small increments the conductances are
\(w_j=\lambda_j j^2\). On a path starting at \(K\) and going
outward, let
\[
 H=\max_\ell\left(\sum_{k=K}^{\ell}w_k^{-1}\right)
                        \left(\sum_{j=\ell+1}^{N}\mu_j\right).
\]
The squared weighted path sum costs at most \(4H\) times
its conductance energy. Here is a direct proof. Write
\(Q_\ell=\sum_{k=K}^{\ell}w_k^{-1}\) and use weighted
Cauchy–Schwarz on the vector increments \(g_k\), giving
\[
 \left|\sum_{k=K}^{j-1}g_k\right|^2
   \le 2\sqrt{Q_{j-1}}
                 \sum_{k=K}^{j-1} w_k\sqrt{Q_k}|g_k|^2 .
\]
This uses \(\sum_{k=K}^{j-1}(Q_k-Q_{k-1})/\sqrt{Q_k}
\le2\sqrt{Q_{j-1}}\). Sum against \(\mu_j\) and interchange the
sums. Summation by parts with
\(\sum_{j>\ell}\mu_j\le H/Q_\ell\) gives
\(\sum_{j>k}\mu_j\sqrt{Q_{j-1}}\le2H/\sqrt{Q_k}\):
the first term is at most \(H/\sqrt{Q_k}\), and the rest is
bounded by \(H\int_{\sqrt{Q_k}}^\infty u^{-2}\,du\).
This gives the claimed factor \(4H\). Reverse the path for the
inward version.

For \(K\le\ell<N\),
\[
 \lambda_\ell^{-1}\sum_{j>\ell}\mu_j
 \le 2\exp\!\left[\frac{1-r}{2}(\ell+2)^2
                       -\frac d4(\ell+1)^2\right]<4 .
\]
Indeed the exponent equals
\((1-r)(2\ell+3)/2+(1-r)^2(\ell+1)^2/4\), bounded by
\((1+d/2)/(1+r)+1/(4(1+r)^2)<\log 2\).
Consequently the outward \(H\) is at most
\(4/(K-1)<3\sigma\). In the inward path use
\(\lambda_{K-1}^{-1}<4\),
\(\sum_{k\ge\ell} k^{-2}\le1/(\ell-1)\) and
\(\sum_{j\le\ell}\mu_j\le d(\ell+1)^2/2\), with this sum restricted
to retained cells. Its \(H\) is bounded by
\(2d(K+3)<5\sigma\), since \((\ell+1)^2/(\ell-1)\le K+3\)
for \(7\le\ell<K\). The bound on \(\lambda_{K-1}^{-1}\), and
also \(\lambda_K^{-1}<4\), follow from
\((1-r)(K+2)^2/2\le(2+3\sigma)^2/(2(1+r))<\log4\).

For the large increments, \(|z_j-z_{j+1}|\le\Psi_j/j\)
on the selected edges. Sum their path lengths using the
appropriate one-sided masses. Their energy coefficients are at
most \(4/K\le2\sigma\) on the outward side and
\(2d(K+2)<5\sigma\) inward. Thus for the non-anchor cells the
weighted squared defect is bounded by \(60\sigma\) times
\(\sum_j\lambda_j\Psi_j\), or \(45\sigma\) under floor \(1/4\).
The inward and outward edge sets are disjoint, so use the
larger coefficient once. Taking expectation costs a factor
four to convert each uniform pair to its unnormalized cell
integral.

For cell \(K\) itself use an independent uniform sample to
measure against the anchor. Its expected squared difference is
twice the uniform variance on \(I_K\), bounded by twice the
neighboring-pair expected squared difference. Always
\(D_K^2\le2\Psi_K/K\), and under floor \(1/4\) use
\(D_K^2\le\Psi_K/K\). Multiplying by
\(\mu_K\le d(K+1)/2\) and using \(\lambda_K^{-1}<4\)
gives an additional coefficient at most \(4\sigma\), or
\(2\sigma\) under floor \(1/4\).

The discarded core has radial mass at most \(49d/4\).
The discarded tail has radial mass at most \(e^{-1/(4d)}\le d\).
By the diameter bound their combined contribution is at most
\(27d\), or \(2d\) under floor \(1/4\).
Finally, for every anchor value, ordinary balance gives
\(\int |z-z_K|^2\,d\nu\ge V\). Average over the anchor and apply
the weighted cell estimates. This proves (NW2).

### Width floors outside the core

In the width Taylor identity the positive exponent is bounded
by \(\cos(\pi b)\) whenever at least one of the two radii is
outside the core. Indeed any such width sum is in \([b,2-2b]\)
and so is the reference width sum \(2/3\). On the core square
use exponent coefficient one. After the factor \(1/4\) in the
Taylor identity, the scaled radial density is
\(dxy e^{-x^2-y^2}\). The positive width sums have squared norm
at most \(4M^2\). For \(\beta=\cos(\pi b)\), completing the square
in \(y\) on the first part gives the upper
\[
 \iint_{x,y>0}xy e^{-x^2-y^2+2r\beta xy}\,dx\,dy
 \le \frac{1}{4a_b}+\frac{\pi}{4a_b^{3/2}} .
\]
In fact the integral of \(y e^{-(y-r\beta x)^2}\) on \(y>0\)
is at most \(1/2+r\beta x\sqrt\pi\). On the core square the
integral of \(xy e^{-(x-y)^2}\) is at most
\(\sqrt\pi R^3/2\), by bounding \(y\le R\) and extending its
Gaussian integral to the line. The unchanged negative
curvature argument above gives a debit at least \(dE_{\rm out}/70\).
That argument did not require a width floor. Substitute (NW2)
and use \(a_b\le1\) to obtain (NW3).
Under the global floor \(1/4\), \(M^2\le1/24\), so
\(J_0\le1/48\), which verifies the stated special-case bound.


### A sparse exceptional set of radii

The floor in (NW3) can hold off an arbitrary measurable set \(B\)
of \(t\)-radii. Put
\[
  \widetilde\nu(dt)=\frac{1}{1+r}e^{-t/(1+r)}\,dt,\qquad
  m_B=\widetilde\nu(B).
\]
In (NW3) replace \(2\sqrt\pi R^3\) by \(m_B^2/(1-r)^2\).
Indeed the exceptional contribution only uses pairs with both
radii in \(B\). For them,
\[
 xy e^{-x^2-y^2+2rxy}
   =xy e^{-r(x-y)^2-(1-r)(x^2+y^2)}.
\]
Dropping the nonpositive difference exponent bounds the
exceptional integral by \((m_B/(2(1-r)))^2\). The positive width
factor is bounded by \(4M^2\), giving the asserted price. Thus
\(V\to0\) for any competitive sequence with \(b\gg d^{1/6}\) and
\(m_B=o(d^{3/4})\), without an assumption about the number or the
locations of the exceptional radial intervals. The actual
positive pressure uses two exceptional radii in the same pair.
