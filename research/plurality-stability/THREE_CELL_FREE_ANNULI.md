# Arbitrary changes on disks and rings around a Gaussian tripod

Write \(S_r\) for agreement at planar Gaussian correlation \(0<r<1\)
and \(h=\sqrt{1-r^2}\). All partitions have three ordinary measurable
cells. Write \(T_p=T+pe\) for a regular tripod with vertex at distance
\(p\) from the origin, in any unit direction \(e\).

**Free disk comparison.** Let \(A\) be balanced and assume
\[
 10^{-8}\le h\le .01,\qquad h^3\le p\le .003,\qquad
 b=.46,\quad B=b+h\sqrt{20\log(1/h)}.
\]
Use the [exterior small-fraction condition (1)](THREE_CELL_DISPLACED_CORE.md#statement)
of DAC. If
\[
 \Pr\{L<|X|\le B,\ A(X)\ne T_p(X)\}\le .002hp^2,\qquad
 L=.17\min(p^{2/3},p/\sqrt h),
 \tag{1}
\]
then
\[
                   S_r(T)-S_r(A)\ge .006hp^2 .               \tag{2}
\]
There is **no hypothesis inside the disk** of radius \(L\) beyond
the global partition and balance requirements. It contains the
translated vertex since \(p^{1/3}<.145\) and \(\sqrt h\le .1\).
Even changing every label there is allowed. As \(h\) decreases
with \(p\) fixed, the radius eventually becomes independent of
the noise scale. A mass allowance alone would give a free radius
of order \(p\sqrt h\).

FAJ1–FAJ2 apply at every positive correlation without balance.
FAJ3 allows a union of arbitrary exceptional sets in different
rings and retains their signed mass changes. FAJ4 proves (2).

## FAJ1. A Euclidean comparison inside the Gaussian law

Suppose \(U=T_p\) off a measurable set \(D\) in the physical ring
\(a\le |x|\le u\), \(0\le a\le u<\infty\). Define
\[
 \lambda=(1+r)^{-1},\quad C=\lambda/\pi,\quad
 \sigma=\sqrt{2(1-r)},\quad
 Q(t)=u^2-a^2+(u+a)t+t^2/4 .
\]
Let \(g_\sigma\) be the centered planar Gaussian density with
coordinate variance \(\sigma^2\). For \(\delta=y-x,\ t=|\delta|\),
the joint density in \(dx\,dy\) is
\[
 K=Cg_\sigma(\delta)e^{-\lambda |(x+y)/2|^2}.
\]
On pairs touching \(D\) it dominates
\[
 K_0=Cg_\sigma(\delta)e^{-\lambda(u+t/2)^2}.
\]
In fact the midpoint radius lies between \((a-t/2)_+\) and
\(u+t/2\), so \(0\le K-K_0\le C\lambda g_\sigma(\delta)Q(t)\)
there. Use \((a-t/2)_+^2\ge a^2-at\).

The integral of the change in agreement against \(K_0\) is
nonpositive. To see this, use
\[
 e^{-d t}=\frac2{\sqrt\pi}\int_0^\infty
               e^{-v^2-d^2t^2/(4v^2)}\,dv,\qquad d=\lambda u .
\]
Differentiating in \(dt>0\) and substituting \(v\mapsto dt/(2v)\)
gives the negative of the integral, with value one after
normalization at zero. Thus \(K_0\) is a positive mixture of
translation invariant Gaussian kernels. For each kernel translate
and dilate the [finite-area Euclidean comparison, J11–J13](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement).
The agreement difference is supported on pairs touching a finite
area set, so the mixture integrates absolutely against it. The
one-dimensional [Riesz inequality (1.2)](https://arxiv.org/pdf/math/0506336)
used there applies to the finite third-label fibers and a symmetric
decreasing kernel. Here the mixture step keeps precisely this
translation invariant comparison available.

A positive change in agreement requires a reference disagreement.
Consequently
\[
 S_r(U)-S_r(T_p)\le C\lambda\,\mathbb E[Q(t)N_D(\delta)],     \tag{3}
\]
where \(\delta\sim g_\sigma\) and \(N_D(\delta)\) is the planar
area of starting points \(x\) with \(T_p(x)\ne T_p(x+\delta)\)
and at least one endpoint in \(D\). The changed partition contributes
no perimeter, regularity constant or count of junctions to (3).

## FAJ2. Reference crossings and interaction between rings

Put \(I(t)=u+p+t-(a-p-t)_+\). Each segment counted in (3)
crosses a reference ray, outside a null set. On the ray with
direction \(\tau\) and unit normal \(n\), write
\(x=pe+s\tau-v\delta,\ 0\le v\le1\).
The crossing is within \(t\) of an endpoint in the ring, so
\((a-p-t)_+\le s\le u+p+t\). The Jacobian is \(|n\cdot\delta|\).
The union bound over the three rays and the separate bound
\(N_D\le 2|D|\) give the following valid cost for (3), with
\(|D|\) denoting ordinary area:
\[
 E(D)=C\lambda\min\left\{2|D|\mathbb E Q(t),
       \ 3\mathbb E[|\delta_1| I(t) Q(t)]\right\}.            \tag{4}
\]
One can also use \(I(t)\le u-a+2p+2t\). In particular a thin
ring pays for its own radial width and the noise length.

Let \(D_i\) be disjoint sets in such rings, in a common bounded
disk. Form \(U\) by using \(A\) on their union and \(T_p\)
elsewhere. For \(f_i=1_{D_i}(\mathbf e_{A}-\mathbf e_{T_p})\),
using label basis vectors, expansion of the agreement gives
\[
 S_r(U)-S_r(T_p)\le\sum_i E(D_i)+
          \sum_{i\ne j}\mathbb E[f_i(X)\cdot f_j(Y)].         \tag{5}
\]
Each single-set change has exactly the linear terms and its own
diagonal quadratic term. The ordered cross terms converge absolutely
even for countably many sets, since the total absolute integrand
is bounded by two. They cost at most twice the probability of
hitting different sets, and can have either sign. No separation
is required for (5).

## FAJ3. Combining exceptional sets with the exterior flux

Return to the numerical range and exterior condition of (1).
Allow any such union \(D\) inside radius .30. Assume (1) with
\(\{|X|\le B,\ X\notin D\}\) in place of its annulus.
Let \(E_*\) denote the right side of (5), and put
\[
 m=\int\sum_i f_i\,d\gamma_2 .
\]
Use the unit direction \(d\) of [DAC4](THREE_CELL_DISPLACED_CORE.md)
with \(d\cdot F_b(T_p)>.783p\). Then
\[
 S_r(T)-S_r(A)\ \ge\
 .0196hp^2-E_*+.75hp\, d\cdot m .                            \tag{6}
\]
Thus cancellations in the mass over all rings can be kept.
If different sets are separated by \(h\sqrt{22\log(1/h)}\),
their total cross term is at most \(2h^{10}\). Indeed condition
on \(X\) in the union, use \(|X-rX|\le .30h^2\), and apply the
planar normal tail beyond \(\sqrt{20\log(1/h)}\).

For the proof use \(J_b,F_b\) of
[DAC1–DAC2](THREE_CELL_DISPLACED_CORE.md#dac1-the-exterior-flux-at-an-arbitrary-cut).
The price in the direction of \(F_b(A)\) (any direction if zero)
and the estimates there give
\[
 S_r(A)-S_r(T)\le J_b(A)-.75hp\,d\cdot F_b(A)+.2878hp^2 .
\]
Here \(|F_b(A)|/r\ge d\cdot F_b(A)\).
For \(U\) in (5), passing from full gain to the gain on \(|X|<b\)
omits only changed pairs with \(|X|\ge b,\ Y\in D\).
Their probability is at most \(h^{10}\) by conditioning on \(Y\).
Also
\[
 |F_b(U)-F_b(T_p)-m|\le2\sqrt2 h^{10}.
\]
Indeed the integral of the smoothed change on the full radial
line equals \(m\) by the Gaussian marginal. The omitted integral
is bounded by the preceding probability times \(\sqrt2\), and
at radius \(b\) the chance of hitting \(D\) is at most \(h^{10}\)
since \(rb-.30\ge h\sqrt{20\log(1/h)}\).

The transfer from \(U\) to \(A\) now uses the
[DAC5 marginal and boundary density estimates](THREE_CELL_DISPLACED_CORE.md#dac5-transfer-to-a-measurable-partition)
with \(\mu=.002hp^2\). Together with DAC3–DAC4 this gives
\[
 \begin{split}
 J_b(A)&\le .275hp^2+E_*+2\mu+2h^{10},\\
 d\cdot F_b(A)&\ge .783p+d\cdot m-
        \sqrt2((1+3/h)\mu+3h^{10})\ge .782p+d\cdot m .
 \end{split}
\]
Substitution proves (6) using \(p\ge h^3\).

## FAJ4. A disk at all relative scales

For the disk \(D\) in (1), put \(q=p^{2/3},\ H=h/q,\ k=.17\)
and \(s=1.0001\), so \(\sigma\le sh\). We have \(p/q<.145\),
\(L\le kq<.30\), and
\[
 |m|\le\sqrt2\,\gamma_2(D)\le L^2/\sqrt2<.003p.
\]
We show \(E(D)<.011hp^2\). When \(H\le .1\), use the ray
bound in (4), with \(Z\) standard planar Gaussian. After dividing
by \(hp^2=hq^3\), this costs at most
\[
 .24s\,\mathbb E\big[|Z_1|(k+.145+.1s|Z|)
             (k^2+.1sk|Z|+(.1s|Z|)^2/4)\big]<.0061 .
\]
Here \(3C\lambda<.24\), and the four moments
\(\mathbb E |Z_1||Z|^j\), \(j=0,1,2,3\), are
\(\sqrt{2/\pi},4/\pi,3\sqrt{2/\pi},16/\pi\) by polar integration.

When \(.1\le H\le1\), use the area bound and \(2\pi C\lambda<.501\).
The normalized cost is at most
\[
 .501 k^2(k^2/H+ks\sqrt{\pi/2}+s^2H/2)<.011 .
\]
The expression is convex in \(H\), so check both endpoints.
For \(H\ge1\) use \(L=kp/\sqrt h\). The normalized area bound is
\(.501 k^2((L/h)^2+s\sqrt{\pi/2}(L/h)+s^2/2)\),
largest at \(H=1\) since \(L/h=kH^{-3/2}\).
Now (6) gives (2).

Run [the directed checks](check_three_cell_free_annuli.py)
with python-flint and assertions enabled for the numerical
inequalities. The unresolved step is to control the portion outside
the free sets for general maximizers. For example, taking a fixed
disk of radius .30 as one set in (4) leaves an upper cost of
order \(h\) as \(p,h\to0\), against a reserve of order \(hp^2\).
Unrestricted coverage is unchanged.
