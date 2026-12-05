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
