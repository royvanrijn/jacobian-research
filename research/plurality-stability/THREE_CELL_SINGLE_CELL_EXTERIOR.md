# One spectator exterior determines the full simplex exterior

Let \(0<r<1\). Let \(A\) be an actual balanced planar Gaussian noise-stability maximizer. Use its adjusted stationary score winner equation with constant prices. Suppose for one label \(0\) that
\[
 1_{A_0}=1_W\quad\text{a.e. on }B_R^c,\qquad 0<R<\infty,
\]
where \(W\) is a centered wedge of opening \(\theta\in(\pi/2,\pi)\). Then both boundary rays of \(W\) are exact binary isolated ends of \(A\), their incident pairs are distinct, and all prices are equal. The existing conditional exterior comparison (CE1–CE6) consequently gives \(\theta=2\pi/3\) and a regular simplex exterior. At that angle the simplex and \(A\) agree outside the explicit disk \(B_{2R}\). In particular for an actual balanced maximizer the exact product compact pinning gives:
- \(A=T\) if \(r\ge1/(1+10^{-9})\) and \(R\le1/80000\).
- \(A=T\) if \(r\in[.892,1)\) and \(R\le1/(2\cdot10^8)\).

Exact agreement of one label outside the disk is the geometric hypothesis. Its two binary ends and the required exterior shape follow from the score equations.

## An exact single-label boundary ray identifies its companion

Let \(u\) be an outward unit vector along either boundary of \(W\), and write \(x=su+vn\), with \(n\) the inward normal into \(W\). Let \(U_a=T_r1_{A_a}\) and write \(\beta_a\) for the corresponding constant price. On the boundary ray for \(s>R\), continuity and the stationary inequalities show that \(U_0(su)-\beta_0\) equals
\(\max_{a\ne0}(U_a(su)-\beta_a)\). Indeed the strict wedge side belongs to \(0\) and the opposite open side contains only the other labels almost everywhere. The equality for at least one of the two companions then holds at every point of the ray. Both score contrasts are real analytic in \(s\). If neither pair contrast vanished identically after subtracting its price difference, the union of their zero sets would be countable and could not cover the ray. Therefore for a fixed \(a\ne0\)
\[
 U_0(su)-U_a(su)=\beta_0-\beta_a \qquad(s\in\mathbb R).
\]

Put \(\sigma^2=1-r^2\). The conditional Gaussian mean \(rsu\), for large negative \(s\), is at distance tending to infinity from \(W\cup B_R\). Thus \(U_0(su)\to0\), and the displayed price difference is at most zero. For large positive \(s\), since \(\theta>\pi/2\), the entire forward halfplane \(s'>R\) has \(A_0=\{v'>0\}\) there. It follows that \(U_0(su)\to1/2\), and \(U_0-U_a\ge2U_0-1\) gives the opposite inequality. Hence the price difference is zero. There cannot be two companions on the same ray, since if both tied, all three raw scores on the line would equal \(1/3\), contradicting that limit.

The entire line identity and longitudinal Gaussian injectivity give
\[
 \int (1_{A_0}-1_{A_a})(s,v)\,d\gamma_{\sigma^2}(v)=0
                      \qquad\text{for a.e. }s .
\]
On \(s>R\) the first indicator has transverse mass \(1/2\) and occupies the inward half-line. The second must occupy its complete complement, because the two indicators are disjoint. Thus the binary end is exact on this full halfplane and has tangential cutoff \(R\).

## The companions are distinct

If the same \(a\) occupied the opposite side on both of the preceding halfplanes, examine \(x=-s u_+\) as \(s\to+\infty\), where \(u_+\) is the upper cone direction. Its projection onto the lower cone direction is \(-s\cos\theta>0\). It is also on the outer side of that lower arm at distance proportional to \(s\) from its boundary. Hence the conditional Gaussian distribution is asymptotically supported in the outer region of the lower exact binary halfplane, so \(U_a(-s u_+)\to1\) and \(U_0(-s u_+)\to0\). This contradicts the identically zero upper arm contrast on its supporting line.

Thus the two ends are distinct and all prices are equal. The hypotheses of the conditional exterior comparison CE1–CE6 are fulfilled exactly. Its angle argument applies to stationary winners: it uses the positive slice identities, one-dimensional Gaussian likelihood ordering, and the raw winner inequalities after equality of prices. It gives \(\theta=2\pi/3\). When the opening is initially known to be \(2\pi/3\), this angle argument is unnecessary.

## The exact compact radius

After rotation write \(u_\pm=(1/2,\pm\sqrt3/2)\), \(s_\pm=u_\pm\cdot x\), and let \(+\) denote the companion on the upper arm. Relabel the two other reference sectors accordingly. Put \(d_a=1_{A_a}-1_{T_a}\) and let
\[
 \psi(s)=
 \begin{cases}s+R,&s<-R,\\0,&|s|\le R,\\s-R,&s>R.\end{cases}
\]
The two Gaussian slice identities for \(A\) and \(T\), integrated with longitudinal weights \(\psi(s_\pm)\) against the shared planar \(N(0,\sigma^2 I)\) measure \(\mu\), give
\[
 \int \psi(s_+)\,d_+\,d\mu=0,\qquad
 \int \psi(s_-)\,d_-\,d\mu=0 .
\]
The \(d_0\) terms vanish wherever the weights are nonzero since \(|x|\ge|s_\pm|>R\) there. The same observation and \(\sum d_a=0\) give
\[
 \int [\psi(s_+)-\psi(s_-)]d_+\,d\mu=0.
\]
Outside the disk where the spectator is exact, \(d_+>0\) is possible only below the horizontal bisector, and \(d_+<0\) is possible only above it. The bracket has the sign of the vertical coordinate, strictly off its zero set whenever either longitudinal coordinate lies off \([-R,R]\), except on the horizontal line of zero area. Inside the disk it vanishes. Hence a change of the upper label outside \(\{|s_+|\le R,\ |s_-|\le R\}\) is impossible. The other deviations there vanish by the spectator hypothesis and the label sum. The parallelogram is contained in \(B_{2R}\), since both projection inequalities together imply \(|x_1|+\sqrt3|x_2|\le2R\).

Apply strict mixed-tag compact pinning to an actual maximizer. This comparison uses maximality only after the exterior and its radius have been proved.

If the wedge opening is known to be \(2\pi/3\), the exterior
recovery through \(B_{2R}\) holds for adjusted stationary winners.
The compact optimality step uses actual maximality.

[Two-end angle comparison](THREE_CELL_TWO_END_CONDITIONAL_RIGIDITY.md) · [Strict compact comparison](THREE_CELL_MIXED_TAG_PRODUCT_PINNING.md) · [Full-line slice identities](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md).

## Two thin incident arms suffice under tagged cone confinement

Let \(A\) be an actual maximizer, \(\sigma=\sqrt{1-r^2}\), \(r\ge1/(1+10^{-9})\), and suppose a centered regular simplex \(T\) has the following exterior confinement. Outside \(B_\ell\) all transfers lie in its three outward cones of aperture less than \(\pi/6\) about each ray, and every transfer uses the two incident labels of its cone. Assume \(\ell>w>0\). On the two arms incident to a common label \(0\) require all transfers to have normal absolute width at most \(w\le4\sigma/5\). The opposite arm need only satisfy the original tagged cone condition, with no thin width bound or graph. Put
\[
 R_1=\sqrt{[(\ell+3\sigma)/r]^2+w^2}.
\]
Then \(A_0=T_0\) outside \(B_{R_1}\). In particular \(A=T\) if \(2R_1\le1/40000\).

For each of the selected arms with outward tangent \(u\), the entire forward halfplane \(s=x\cdot u>\ell\) lies outside the core and does not meet the two other cones, since every vector in them makes an obtuse angle with \(u\). Thus it is binary, with the two reference tags outside the strip of width \(w\). The proof of (XT2) localizes its unique analytic graph for \(s>(\ell+3\sigma)/r\), and bounded isolated-end straightening makes the graph constant on a tail. Along that constant-offset supporting line the pair pressure is constant on the full line by analyticity. Its negative half-infinite continuation sees the reference spectator of that arm with conditional probability tending to one: the negative ray is strictly inside the corresponding sector and separated by a positive angle from all three defect cones. Thus the price difference is zero. Its positive continuation in the bounded binary end gives the usual pressure \(\pm[2\Phi((r-1)b/\sigma)-1]\) for the constant offset \(b\). Hence \(b=0\). The graph's uniqueness in the strip and the entire-line score equality give exact reference agreement for \(s>(\ell+3\sigma)/r\).

All remaining defects of label \(0\) are in the core or in these two thin tubes at longitudinal distance at most \((\ell+3\sigma)/r\), because the opposite arm's tags exclude label \(0\). This establishes the asserted spectator exterior radius. The preceding one-label promotion and fixed-radius compact pinning finish the comparison.

For arbitrary maximizers the microscopic width bounds on the selected two arms remain an entry condition.

## Why finite fitted collars and small total regret do not force a bounded end by themselves

The [exact binary construction](THREE_CELL_BINARY_TAIL_DIRECTION_OBSTRUCTION.md) gives, at fixed \(r\), balanced graphs \(h_\epsilon\) with \(\operatorname{Lip} h_\epsilon\le\epsilon\) and exact constant-pressure winner inequalities on the entire positive longitudinal halfplane, yet with no limit of \(h_\epsilon(s)/s\). Its chosen Gaussian-balanced intercept is \(O(\epsilon)\). Indeed write \(h_\epsilon=p+H_\epsilon\) with \(|H_\epsilon(x)|\le\epsilon|x|\). Balance gives \(|\Phi(p)-1/2|\le\phi(0)\epsilon\mathbb E|X|\) by the mean-value bound for \(\Phi\). This implies \(|p|\le 2\epsilon\) for \(0<\epsilon<1/10\), since \(\phi(.2)>.39\) and \(\phi(0)\mathbb E|X|<.32\).

Thus on any prescribed finite window \([-M,M]\), the height is bounded by \((2+M)\epsilon\), the slope by \(\epsilon\), and the pressure magnitude by
\[
 \frac{\sqrt{2/\pi}}{\sigma}\mathbb E |(1-r)p+H_\epsilon(\sigma Z)|
 \le 3\epsilon
\]
using \((1-r)/\sigma\le1\). Relative to the centered line the Gaussian mismatch is bounded by \(\phi(0)\mathbb E|h_\epsilon(X)|=O(\epsilon)\), and its Gaussian first-order score regret by \(\phi(0)\mathbb E[h_\epsilon(X)^2]/2=O(\epsilon^2)\). These statements hold for arbitrarily small \(\epsilon\) with \(r\) fixed. No rotation produces a bounded or sublinear end since the asymptotic direction does not exist. This is a stationary binary exterior example, so it leaves intact arguments requiring genuine global three-way maximality or coupling information from other arms.
