# A level-set lower bound for three-cell noise sensitivity

Near \(\rho=1\) the noise sensitivity of a partition is close to its
Gaussian perimeter times \(\theta\sqrt{2/\pi}\), \(\theta=\arccos\rho\).
The perimeter is an upper bound to first order, so it cannot rule out
competitors by itself. This note proves a lower bound of the same first
order for every measurable three-cell partition. It uses the perimeters of
the level sets of the gap between the two largest noisy scores. The
bound is an identity for two complementary half-spaces through the origin.
For a balanced maximizer it gives an explicit necessary condition (LS5).
The bound does not yet give a near-one entrance. The missing step is a
rounding inequality at noise scale, stated at the end as an open
obligation together with the numerical size of its junction term.
A companion bound (TR1) controls the average perimeter of random priced
threshold partitions of the scores. It is exact on the edges of the score
simplex, so smooth interfaces cost nothing there (TR2). Both forms
provably lose order \(\theta\) at a junction (TR4). The remaining content
of the obligation is therefore a bound on the number of noise-scale
junctions of a maximizer.

## Setting

Fix \(\rho\in(0,1)\), \(\sigma=\sqrt{1-\rho^2}\) and
\(\theta=\arccos\rho\). Let \(\gamma\) be the standard Gaussian measure on
\(\mathbb R^n\), \(T_\rho h(x)=\mathbb E\,h(\rho x+\sigma Z)\), and
\(I=\phi\circ\Phi^{-1}\) on \([0,1]\). For a measurable partition
\(A=(A_1,A_2,A_3)\) put \(f_i=T_\rho 1_{A_i}\), so that \(f_i\ge0\) and
\(f_1+f_2+f_3=1\). Let \(\ell(x)\) be the label of \(x\) and

\[
 S_\rho(A)=\sum_i\int_{A_i}f_i\,d\gamma ,\qquad
 N(A)=1-S_\rho(A)=\mathbb E\,[1-f_\ell].
\]

Order the scores as \(f_{(1)}\ge f_{(2)}\ge f_{(3)}\) and define the
gap \(G=f_{(1)}-f_{(2)}\in[0,1]\), the own margin
\(D=f_\ell-\max_{j\ne\ell}f_j\), and the remaining score
\(f_{\rm rem}=1-f_\ell-\max_{j\ne\ell}f_j\ge0\), which is the score of the
label that is neither \(\ell\) nor the best other label. Write
\(\mathcal P_\gamma\) for Gaussian perimeter and

\[
 P_A(u)=\mathcal P_\gamma(\{G>u\}),\qquad 0<u<1 .
\]

Away from the triple points, \(\{G\le u\}\) is a thin band around the
interfaces, and both of its sides are counted in \(P_A(u)\). Thus
\(P_A(u)\) is close to \(2\mathcal P_\gamma(A)\) for small \(\sigma\).

## The bound

**Lemma (LS1).** For every partition,
\(N(A)=\frac12\mathbb E[1-D]+\frac12\mathbb E f_{\rm rem}\), and
\(D\le G\) pointwise. Hence

\[
 N(A)\ge\tfrac12\,\mathbb E[1-G]+\tfrac12\,\mathbb E f_{\rm rem},
\]

with equality if and only if almost every point carries a label of
largest score.

*Proof.* Since \(1-f_\ell=\max_{j\ne\ell}f_j+f_{\rm rem}\), we have
\(\frac12(1-D)+\frac12f_{\rm rem}=1-f_\ell\). If \(\ell\) has the largest
score then \(D=G\); otherwise \(\max_{j\ne\ell}f_j=f_{(1)}\ge f_\ell\), so
\(D\le0\le G\), with \(D<G\) unless \(f_\ell\) ties for the largest score. \(\square\)

**Lemma (LS2).** For \(i\ne j\) and every \(x\),

\[
 |\nabla(f_i-f_j)(x)|\le\frac\rho\sigma\big(I(f_i)+I(f_j)\big)
   \le\frac{2\rho}\sigma\,I\Big(\frac{1+|f_i-f_j|}2\Big).
\]

*Proof.* Gaussian integration by parts gives
\(\nabla T_\rho h(x)=(\rho/\sigma)\,\mathbb E[h(\rho x+\sigma Z)Z]\).
Fix a unit vector \(v\). Among measurable \(0\le k\le1\) with
\(\mathbb E k(Z)=p\), the bathtub principle maximizes
\(\mathbb E[k(Z)\langle v,Z\rangle]\) by the indicator of
\(\{\langle v,Z\rangle>\Phi^{-1}(1-p)\}\), with value \(I(p)\). Apply this to
\(k=1_{A_i}(\rho x+\sigma\,\cdot)\) with direction \(v\) and to
\(1_{A_j}(\rho x+\sigma\,\cdot)\) with direction \(-v\). This gives the
first inequality. For the second, put \(s=f_i+f_j\le1\) and
\(u=|f_i-f_j|\le s\). Since \(I'(p)=-\Phi^{-1}(p)\),

\[
 \frac{d}{ds}\Big[I\Big(\frac{s+u}2\Big)+I\Big(\frac{s-u}2\Big)\Big]
 =-\frac12\Big[\Phi^{-1}\Big(\frac{s+u}2\Big)+\Phi^{-1}\Big(\frac{s-u}2\Big)\Big]\ge0
\]

exactly when \((s+u)/2\le1-(s-u)/2\), that is \(s\le1\). The value at
\(s=1\) is \(2I((1+u)/2)\) because \(I(p)=I(1-p)\). \(\square\)

**Theorem (LS3).** For every measurable three-cell partition \(A\) of
\(\mathbb R^n\),

\[
 1-S_\rho(A)\;\ge\;\frac12\,\mathbb E f_{\rm rem}
   +\frac\sigma{4\rho}\int_0^1\frac{(1-u)\,P_A(u)}{I\big((1+u)/2\big)}\,du .
 \tag{LS3}
\]

*Proof.* If two cells are null, both sides vanish. Otherwise every
\(f_i-f_j\) is a nonzero real-analytic function, because \(T_\rho\) is
injective. Hence the tie set \(N_0=\bigcup_{i\ne j}\{f_i=f_j\}\) is
Lebesgue-null. Off \(N_0\) the order of the scores is locally constant.
There \(G=f_a-f_b\) for the top two labels \(a,b\), with
\(f_a+f_b\le1\), and LS2 gives

\[
 |\nabla G|\le L(G),\qquad L(u)=\frac{2\rho}\sigma\,I\Big(\frac{1+u}2\Big).
\]

The function \(G\) is Lipschitz. The layer-cake formula gives
\(\mathbb E[1-G]=\int_0^1\gamma(G<s)\,ds\). Fix \(s\) and put
\(E_s=\{G<s\}\setminus(N_0\cup\{\nabla G=0\})\). The coarea formula
with the Gaussian density gives

\[
 \gamma(G<s)\ge\gamma(E_s)
   =\int_0^s\int_{\{G=u\}\cap E_s}\frac{d\mathcal H_\gamma^{n-1}}{|\nabla G|}\,du
   \ge\int_0^s\frac{\mathcal H_\gamma^{n-1}(\{G=u\}\setminus
          (N_0\cup\{\nabla G=0\}))}{L(u)}\,du .
\]

Applying the coarea formula to \(N_0\) and to \(\{\nabla G=0\}\) shows
that, for almost every \(u\), these sets meet \(\{G=u\}\) in an
\(\mathcal H^{n-1}\)-null set. For almost every \(u\), the set
\(\{G>u\}\) has locally finite perimeter. Its topological boundary
lies in \(\{G=u\}\), so
\(\mathcal H_\gamma^{n-1}(\{G=u\})\ge P_A(u)\). Tonelli's theorem gives
\(\mathbb E[1-G]\ge\int_0^1(1-u)P_A(u)/L(u)\,du\). LS1 completes the
proof. \(\square\)

The first inequality of LS2 gives a slightly sharper weighted form. In it,
\(L(G)\) becomes \((\rho/\sigma)(I(f_{(1)})+I(f_{(2)}))\) inside the coarea
integral. The table below reports both forms.

## Sharpness

**Proposition (LS4).**

1. \(\displaystyle\int_0^1\frac{1-u}{I((1+u)/2)}\,du=\frac4{\sqrt{2\pi}}\).
   Hence the perimeter term of (LS3) equals
   \(\tan\theta\,\sqrt{2/\pi}\,p\) when \(P_A\equiv2p\).
2. For \(A_1=\{x_1>0\}\), \(A_2=\{x_1<0\}\), \(A_3=\emptyset\), both
   sides of (LS3) equal \(\theta/\pi\).

*Proof.* Substitute \(u=2\Phi(t)-1\). Then \(du=2\phi(t)\,dt\),
\(1-u=2\bar\Phi(t)\) and \(I((1+u)/2)=\phi(t)\), so the integral is
\(4\int_0^\infty\bar\Phi=4/\sqrt{2\pi}\).

For the half-spaces, \(G=|2\Phi(\rho x_1/\sigma)-1|\) and
\(f_{\rm rem}=0\). The level set \(\{G=u\}\) consists of the two
hyperplanes \(x_1=\pm(\sigma/\rho)t\), so \(P_A(u)=2\phi(t\tan\theta)\).
The same substitution turns the right side of (LS3) into
\(2\tan\theta\int_0^\infty\bar\Phi(t)\phi(kt)\,dt\) with
\(k=\tan\theta\). For independent standard normals \(V,W\), this
integral equals
\(k^{-1}\mathbb P(V>0,\,W>V/k)=\arctan(k)/(2\pi k)\). The right side is
therefore \(\theta/\pi\). This is Sheppard's value
\(\mathbb P(\operatorname{sign}X_1\ne\operatorname{sign}Y_1)=\theta/\pi\)
for \(1-S_\rho(A)\). \(\square\)

Every inequality in the proof is an equality in case 2. The own label is
always the top label, the bathtub extremizer is a half-space, and
\(\nabla G\) never vanishes off the interface. By (D4) of the
[simplex expansion](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex),
\(1-S_\rho(T)=\theta\sqrt{2/\pi}\,\mathcal P_\gamma(T)-\beta_3\theta^2+O(\theta^4)\).
So (LS3) is sharp to first order whenever \(P_A(u)/2\) is close to the
interface perimeter. It loses only at second order, at the triple
points (see the table).

## Consequence for balanced maximizers

**Corollary (LS5).** Let \(T\) be the regular simplex partition, with
\(S_\rho(T)\) given by (D0) of the
[simplex expansion](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex).
If \(S_\rho(A)\ge S_\rho(T)\), then

\[
 \widehat P_\rho(A):=
 \frac{1}{\tan\theta\sqrt{2/\pi}}\Big[\frac12\,\mathbb E f_{\rm rem}
   +\frac\sigma{4\rho}\int_0^1\frac{(1-u)P_A(u)}{I((1+u)/2)}\,du\Big]
 \le\frac{1-S_\rho(T)}{\tan\theta\sqrt{2/\pi}} .
\]

In particular, every balanced maximizer satisfies this, in any
dimension. Conversely, a balanced partition with \(\widehat P_\rho(A)\)
above the right side is strictly less stable than \(T\).

The right side is
\((\theta/\tan\theta)\mathcal P_\gamma(T)-\beta_3\theta/\sqrt{2/\pi}+O(\theta^2)\),
which is less than \(\mathcal P_\gamma(T)\) by order \(\theta\). It equals
\(\mathcal P_\gamma(T)-.0548\,\theta\) at \(\rho=.995\) and
\(\mathcal P_\gamma(T)-.127\,\theta\) at \(\rho=.9\). The proof is LS3 with
\(1-S_\rho(A)\le1-S_\rho(T)\).

## Triple points of priced fixed points

**Remark (LS6).** Suppose that \(A_i=\{f_i+c_i>f_j+c_j\ \forall j\ne i\}\)
up to null sets for prices \(c\in\mathbb R^3\), and let
\(\Delta=\max|c_i-c_j|\). At any point \(x_0\) where
\(f_1+c_1=f_2+c_2=f_3+c_3\), we have
\(f_i(x_0)=\frac13+\bar c-c_i\ge\frac13-\frac23\Delta\), where
\(\bar c\) is the mean price. This follows because the three values
\(f_i+c_i\) are equal and \(\sum f_i=1\). Thus every label holds Gaussian mass
\(N(\rho x_0,\sigma^2 I)\) at least \(\frac13-\frac23\Delta\) at every triple
point.

This exact noise-scale density is the input that a junction count needs.
For example, take a Plateau lens of label 3 and length
\(\lambda\sigma\) on an interface. It lies in the \(120^\circ\) tangent
wedge at each tip and within distance \(\lambda\sigma\) of the tip. So
label 3's share at a planar tip is at most \((1-e^{-\lambda^2/2})/3\),
plus the Gaussian tail of the distance from the tip to the rest of
\(A_3\) and the shift \(|x_0-\rho x_0|\). A priced fixed point with small
\(\Delta\) therefore has no short lens that is far from the rest of
\(A_3\).

## Numerical behaviour (exploratory)

The following values come from grid quadrature with the planar explorer's
truncated box. They have no error enclosure and prove nothing. They were
produced by `explore_three_cell_level_set_chain.py table`. The columns are
\(N=1-S_\rho\), the right side of (LS3) ("chain"), and the weighted form
("sharp"). For the simplex, \(N\) agrees with (D0) to within
\(2\cdot10^{-5}\). The
grid maximum of \(|\nabla G|/L(G)\) on \(.02<G<.98\) is \(1.001\)–\(1.003\),
consistent with LS2 up to differentiation error.

| \(\rho\) | simplex \(N\) | chain | sharp | \(\mathbb E f_{\rm rem}/\theta^2\) | \((N-\)chain\()/\theta^2\) | \((N-\)sharp\()/\theta^2\) | \((\widehat P_\rho(T)-\mathcal P_\gamma(T))/\theta\) | strips: chain \(-\,N(T)\) |
|---|---|---|---|---|---|---|---|---|
| .900 | .209171 | .200642 | .201997 | .1637 | .0419 | .0353 | \(-.176\) | \(+.01398\) |
| .950 | .148566 | .144337 | .144987 | .1657 | .0419 | .0355 | \(-.151\) | \(+.02385\) |
| .980 | .094436 | .092752 | .093005 | .1670 | .0420 | .0356 | \(-.130\) | \(+.02058\) |
| .990 | .066971 | .066129 | .066255 | .1674 | .0420 | .0358 | \(-.119\) | \(+.01510\) |
| .995 | .047461 | .047039 | .047101 | .1677 | .0422 | .0359 | \(-.111\) | \(+.01061\) |

For the simplex, the loss \(N-{}\)chain is \(.042\theta^2\), all at the
triple point. The level sets of \(G\) cut the junction short, so the average
of \(P_T(u)/2\) falls below \(\mathcal P_\gamma(T)\) by order
\(\theta\). The gain \(\frac12\mathbb E f_{\rm rem}\approx.084\theta^2\)
offsets only part of this. For comparison, the exact second-order
coefficient of \(N(T)\) is \(\beta_3=.0300\). For the balanced three-strip
partition, the right side of (LS3) exceeds \(1-S_\rho(T)\) at every
listed \(\rho\). Up to grid error, LS5 alone therefore excludes the strips there.

With `explore_three_cell_level_set_chain.py lens .99 .8 ...`, a Plateau lens
of label 3 and length \(\lambda\sigma\) was put on one simplex arm at radius
\(.8\). At \(\rho=.99\) the results, in units of \(\theta^2\), were:

| \(\lambda\) | .25 | .5 | 1 | 1.5 | 2 | 4 |
|---|---|---|---|---|---|---|
| \(N-N(T)\) | \(+.0032\) | \(+.0125\) | \(+.0484\) | \(+.0996\) | \(+.1654\) | \(+.4415\) |
| chain \(-\,N(T)\) | \(-.0397\) | \(-.0332\) | \(-.0092\) | \(+.0229\) | \(+.0547\) | \(+.2525\) |

Among the tested lengths, LS3 alone excludes these lenses only for
\(\lambda\ge1.5\); the sign changes between \(\lambda=1\) and \(1.5\).
Shorter lenses differ from \(T\) on a set of mass
\(O(\lambda^2\sigma^2)\). Their excess \(N-N(T)\) is smaller than the
second-order loss of (LS3). By LS6 they are not priced fixed points with
small price spread.

## A rounding form with exact edges

LS5 bounds level-set perimeters, not the perimeter of a partition. The
next bound averages the perimeters of genuine partitions: the priced
threshold partitions of the score vector. For one set this is Neeman's
random-level rounding, with the same weight and the same constant
(Neeman, *Testing surface area with arbitrary accuracy*, STOC 2014,
arXiv:1309.1387, Theorem 2.1). De, Mossel and Neeman threshold
\(k\) scores with random offsets, with nonsharp constants
(arXiv:1701.01483, proof of Lemma 10). We did not find the sharp
three-cell form below in the literature.

Let \(\Delta=\{p\in[0,1]^3:p_1+p_2+p_3=1\}\) and \(F=(f_1,f_2,f_3)\). For a
*tripod centre* \(q\in\Delta\), let \(A^q\) assign to \(x\) the least
label \(i\) that maximizes \(f_i(x)-q_i\). A *design* is a nonnegative
\(\psi\in L^1(\Delta,dq_1\,dq_2)\). For a pair \(a<b\) with third label
\(k\), use the coordinates \(v=q_a-q_b\) and \(s=q_k\) on \(\Delta\). Then
\(q_a=(1-s+v)/2\), \(q_b=(1-s-v)/2\), \(0\le s\le1-|v|\) and
\(dq_1\,dq_2=\frac12\,dv\,ds\). Put

\[
 \tilde\psi_{ab}(p)=\frac12\int_{p_k}^{1-|v|}\psi(q(v,s))\,ds,\qquad
 v=p_a-p_b,
\]

and let \(g_{ab}(v)=\frac12\int_0^{1-|v|}\psi(q(v,s))\,ds\) be the
density of \(q_a-q_b\) under \(\psi\). Define

\[
 \Psi_\psi(p)=\sum_{a<b}\big(I(p_a)+I(p_b)\big)\tilde\psi_{ab}(p),\qquad
 D_\psi(p)=\Psi_\psi(p)-\sqrt{\pi/2}\,\big(1-\max_ip_i\big).
\]

**Theorem (TR1).** For every measurable three-cell partition \(A\) of
\(\mathbb R^n\) and every design \(\psi\),

\[
 \int_\Delta\mathcal P_\gamma(A^q)\,\psi(q)\,dq
 \le\sum_{a<b}\int|\nabla(f_a-f_b)|\,\tilde\psi_{ab}(F)\,d\gamma
 \le\frac{1-S_\rho(A)}{\tan\theta\sqrt{2/\pi}}
   +\frac\rho\sigma\int D_\psi(F)\,d\gamma .
\]

*Proof.* If some \(f_a-f_b\) is constant, that constant is attained by
\(q_a-q_b\) only on a null set of \(q\). Otherwise every level set of
\(f_a-f_b\) is Lebesgue-null, by real-analyticity. So for almost every
\(q\) the ties in the maximum are null. At such \(q\) the map
\(q'\mapsto1_{A^{q'}}\) is \(L^1\)-continuous. Perimeter is lower
semicontinuous, so \(q\mapsto\mathcal P_\gamma(A^q)\) is measurable.

By continuity of \(F\), at a boundary point of \(A^q_i\) label \(i\) ties
with some \(j\ne i\) for the maximum of \(f-q\). Hence
\(\partial A^q_i\subset\bigcup_{j\ne i}Z_{ij}(q)\), where
\(Z_{ab}(q)=\{f_a-f_b=q_a-q_b,\ f_k-q_k\le f_a-q_a\}\). Since
\(\mathcal P_\gamma(E)\le\mathcal H^{n-1}_\gamma(\partial E)\) for every set \(E\),

\[
 \mathcal P_\gamma(A^q)=\tfrac12\sum_i\mathcal P_\gamma(A^q_i)
 \le\sum_{a<b}\mathcal H^{n-1}_\gamma(Z_{ab}(q)).
\]

On \(\{f_a-f_b=v\}\) we have \(f_a-q_a=(f_a+f_b+s-1)/2=(s-f_k)/2\). So the
condition \(f_k-q_k\le f_a-q_a\) is equivalent to \(f_k\le s\).
Tonelli's theorem with \(dq_1\,dq_2=\frac12dv\,ds\) gives
\(\int\psi\,\mathcal H^{n-1}_\gamma(Z_{ab}(q))\,dq
=\int dv\int_{\{f_a-f_b=v\}}\tilde\psi_{ab}(F)\,d\mathcal H^{n-1}_\gamma\).
The coarea formula for \(f_a-f_b\), which is Lipschitz by LS2, turns this
into the middle term. LS2 bounds the middle term by
\((\rho/\sigma)\int\Psi_\psi(F)\,d\gamma\). Finally
\(1-\max_if_i\le1-f_\ell\) gives
\(\int\sqrt{\pi/2}(1-\max_if_i)\,d\gamma\le\sqrt{\pi/2}\,(1-S_\rho(A))\), and
\((\rho/\sigma)\sqrt{\pi/2}=1/(\tan\theta\sqrt{2/\pi})\). \(\square\)

**Proposition (TR2).** Let
\(w(v)=\sqrt{\pi/2}\,(1-|v|)/\big(4I((1+|v|)/2)\big)\) on \((-1,1)\).
Then \(\int_{-1}^1w=1\). Suppose \(g_{ab}\le w\) almost everywhere for all three
pairs. Then \(\int_\Delta\psi\le1\), and \(D_\psi\le0\) at almost every point
of \(\partial\Delta\). If \(g_{ab}=w\) for all pairs, then
\(D_\psi=0\) there.

*Proof.* The substitution \(v=2\Phi(t)-1\) gives
\(w(v)\,dv=\sqrt{\pi/2}\,\bar\Phi(|t|)\,dt\), whose integral is
\(\sqrt{\pi/2}\cdot2/\sqrt{2\pi}=1\). Also \(\int_\Delta\psi=\int g_{ab}\le1\).
On the edge \(p_k=0\), put \(v=p_a-p_b\). For the pair \((a,k)\) the range
of \(s=q_b\) runs from \(p_b\) to \(1-|p_a-p_k|=p_b\), so
\(\tilde\psi_{ak}(p)=0\), and likewise \(\tilde\psi_{bk}(p)=0\). The pair
\((a,b)\) gives \(\tilde\psi_{ab}(p)=g_{ab}(v)\). Since \(p_b=1-p_a\) and
\(I(p)=I(1-p)\),

\[
 \Psi_\psi(p)=2I\Big(\frac{1+|v|}2\Big)g_{ab}(v)\le
 \frac{\sqrt{\pi/2}}2(1-|v|)=\sqrt{\pi/2}\,\big(1-\max(p_a,p_b)\big).
\]

At the vertices both sides vanish. \(\square\)

So with an edge-exact design the right side of TR1 charges nothing to
points whose third score vanishes. Smooth interfaces cost nothing to
first order, as the next remark shows.

**Remark (TR3).** Let \(g_{12}=w\) and let \(\psi\) be continuous at the
edge point \(e_v=((1+v)/2,(1-v)/2,0)\). For
\(p=((1-\varepsilon+v)/2,(1-\varepsilon-v)/2,\varepsilon)\),

\[
 D_\psi(p)=\varepsilon\Big[I\Big(\frac{1+|v|}2\Big)\psi(e_v)
   -\frac12\sqrt{\pi/2}\Big]+o(\varepsilon).
\]

Indeed \(\tilde\psi_{12}\) loses \(\frac12\varepsilon\psi(e_v)+o(\varepsilon)\).
The segments for the pairs \((1,3)\) and \((2,3)\) through \(p\) have
\(s\)-length \(2\varepsilon\), and each contributes
\(\varepsilon\psi(e_v)+o(\varepsilon)\). The sum \(I(p_1)+I(p_2)\) is
stationary in \(\varepsilon\), because
\(\Phi^{-1}(p_1)+\Phi^{-1}(p_2)=0\) at \(\varepsilon=0\). Finally
\(\varepsilon I(\varepsilon)=o(\varepsilon)\). Thus \(D_\psi<0\) near the edge
wherever \(\psi(e_v)\) is below its mean
\(\sqrt{\pi/2}/(2I((1+|v|)/2))\) along the line \(q_1-q_2=v\). If
\(g_{12}\le w\), the extra term \(2I((1+|v|)/2)(g_{12}-w)\le0\) is added.

**Remark (TR4).** Every rounding of this kind, and the level-set form,
loses order \(\theta\) at the simplex junction. For the level-set form
this is rigorous: LS3 at \(A=T\) and (D4) give
\(\widehat P_\rho(T)\le\mathcal P_\gamma(T)-\sqrt{\pi/2}\,\beta_3\theta+O(\theta^2)\),
and \(\sqrt{\pi/2}\,\beta_3=.0377\).

For TR1 with an edge-exact probability design we only sketch the
argument. By the Gaussian double-bubble theorem of Milman and Neeman
(Ann. of Math. 195 (2022), arXiv:1805.10961), \(\mathcal P_\gamma(T^q)\)
is at least the three-cluster profile at the masses of \(T^q\). That
profile is smooth near equal masses, by their Hessian formula. Its
tangential gradient vanishes there by symmetry. The cells of \(T^q\) differ from
those of \(T\) only within distance \(O(\sigma(1+t(q)))\) of the arms,
where \(t(q)=\max_{a<b}\Phi^{-1}((1+|q_a-q_b|)/2)\). Under \(\psi\) each
such \(t\) has density \(\sqrt{\pi/2}\,\bar\Phi(|t|)\). Hence the left side of TR1 is
\(\mathcal P_\gamma(T)-O(\theta^2)\). By (D4) its first right-hand term is
\(\mathcal P_\gamma(T)-.0377\,\theta+O(\theta^2)\). Therefore
\((\rho/\sigma)\int D_\psi\,d\mu_T\ge.0377\,\theta-O(\theta^2)\), where
\(\mu_T=F_\#\gamma\) for the simplex. So no design makes \(D_\psi\le0\)
everywhere: the excess sits where all three scores are bounded away from
zero, and it has to be paid for by counting such points.

The following values are exploratory and come from
`explore_three_cell_tripod_rounding.py`. They use grid quadrature, piecewise-linear designs on a
triangular lattice of \(\Delta\), and HiGHS linear programs. They have no error
enclosure.

- **Normalization.** The uniform design \(\psi=2\) is not edge-exact:
  its pairwise densities are \(1-|v|\). For the simplex, the middle term of TR1 is \(.59911\) at
  \(\rho=.995\) and \(.59783\) at \(.98\). The exact value is
  \(\mathcal P_\gamma(T)=.59841\).
- **No pointwise bound.** No symmetric lattice design of resolution 16 achieves
  \(\Psi_\psi\le\lambda\sqrt{\pi/2}\,(1-\max_ip_i)\) at all sample
  points with \(\lambda<1.305\).
- **Vertex singularity.** Edge-exact designs at resolution 40 exist with
  total mass \(.95\), but not with mass \(.98\). Exact \(w\)-marginals force \(\psi\)
  to grow like \(1/(r\sqrt{\log(1/r)})\) at distance \(r\) from a vertex,
  and the lattice cannot represent this. The junction cost of edge-exact
  designs has therefore not been measured.

## What remains for a near-one entrance

LS5 bounds the level-set quantity \(\widehat P_\rho(A)\), not the
perimeter. Turning it into a perimeter bound needs the following
rounding inequality. It is open.

> **Gap (noise-scale junction rounding).** There are explicit
> \(K\) and \(\theta_0>0\) with the following property. For
> \(0<\theta\le\theta_0\), every balanced planar maximizer \(A\) at
> \(\rho=\cos\theta\) satisfies
> \(\mathcal P_\gamma(A)\le\widehat P_\rho(A)+K\theta\).

With LS5, the gap gives the linear perimeter-excess bound

\[
 \mathcal P_\gamma(A)-\mathcal P_\gamma(T)\le K\theta-
  \Big(\mathcal P_\gamma(T)-\frac{1-S_\rho(T)}{\tan\theta\sqrt{2/\pi}}\Big)
  \le K\theta
\]

for balanced planar maximizers. The last inequality holds whenever
the bound of LS5 lies below \(\mathcal P_\gamma(T)\). This is true at every
listed \(\rho\), and for all small \(\theta\) by (D4). The coarse
unpriced entrance of the
[\(10^{-165}\) clock](THREE_CELL_NEAR_ONE_CLOCK_165.md#unpriced-coarse-entrance)
has perimeter excess \(1.17\cdot10^{144}e+108\sqrt e\), where
\(e=\sqrt{2(1-\rho)}\). The linear bound would replace this. The later
packing, transfer and rotation stages keep their own requirements on
\(e\), and they are not affected.

By the grid table, the simplex itself needs \(K\ge.111\) at
\(\rho=.995\). This term comes from its triple point. Heuristically, each
triple point costs about \(.11\theta\), scaled by \(2\pi\) times the
Gaussian density there. So an explicit \(K\) amounts to an explicit bound
on the weighted number of triple points of a maximizer. LS6 supplies the noise-scale density at
each triple point. The missing estimates are an explicit lower bound on
the extra perimeter that each additional triple point forces, and an
error term for the smooth parts of the interfaces. That error should be
\(O(\theta)\), because the two sides of a band have cancelling
first-order curvature terms.

**Route through TR1.** The entrance only needs some balanced partition
close to \(A\) with perimeter excess \(O(\theta)\), not a bound on
\(\mathcal P_\gamma(A)\) itself. If a design \(\psi\) has mass
\(1-\eta\), TR1 gives a threshold partition \(A^q\) with

\[
 \mathcal P_\gamma(A^q)\le\frac1{1-\eta}\Big[
   \frac{1-S_\rho(A)}{\tan\theta\sqrt{2/\pi}}
   +\frac\rho\sigma\int(D_\psi)_+\,d\mu_A\Big],\qquad \mu_A=F_\#\gamma .
\]

For a balanced maximizer the first term in the brackets is at most
\(\mathcal P_\gamma(T)-.0377\,\theta+O(\theta^2)\). By TR2 the smooth
interfaces need no estimate on this route. It still needs three
inputs:

1. A design with \(\eta=O(\theta)\) and \(D_\psi\le0\) on
   \(\{\min_ip_i\le\varepsilon_0\}\).
2. The junction-mass bound \((\rho/\sigma)\int(D_\psi)_+\,d\mu_A\le K\theta\)
   for balanced planar maximizers. This amounts to an \(O(\sigma^2)\) bound
   on the Gaussian mass of the points where all three scores are at least
   \(\varepsilon_0\).
3. Closeness of \(A^q\) to \(A\), and a balancing repair.

By TR4, item 2 cannot be avoided: both routes lose at least
\(.0377\,\theta\) at the simplex junction. On either route the essential
open content is therefore an explicit bound on the weighted number of
noise-scale junctions of a maximizer.
The coarse entrances of the clock bound an analogous triple-score region
by mesoscopic packing, with very large constants. For example the
[unpriced entrance](THREE_CELL_NEAR_ONE_UNPRICED_ENTRANCE.md#first-packing-and-ordinary-balanced-rounding)
gives mass at most \(8\cdot10^{341}e^2\).

## Checks

`check_three_cell_level_set_chain.py` evaluates the closed forms of LS4 in
mpmath at 40 digits. It covers the integral in part 1 and the half-space
equality, in both its substituted and level-set forms, at five angles. It
also samples the monotonicity used in LS2. It rejects a wrong profile
argument, a dropped factor \(\frac12\), and monotonicity beyond \(s=1\).
For TR it checks the following:

- the normalization \(\int w=1\), directly and in probit form;
- the edge identity \(2I((1+|v|)/2)\,w(v)=\sqrt{\pi/2}\,(1-|v|)/2\);
- the area factor \(dq_1\,dq_2=\frac12dv\,ds\);
- the first-order coefficient of TR3, for an explicit polynomial design, by
  direct line integration;
- the constant \(\sqrt{\pi/2}\,\beta_3\).

It rejects a design density without the factor \(1/I\), the area
factor \(1\), and a reversed first-order sign.
It is a control for the analytic proofs, not part of them. The grid
experiments are exploratory and are not replayed by the checker. No
independent replay, formal verification or external review exists.
