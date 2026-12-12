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
An exact identity (EC1) writes the noise sensitivity as
\(\theta\sqrt{2/\pi}\) times the perimeter minus an expected number of
excess crossings along a Gaussian rotation arc. It gives a form of the
comparison with the simplex that loses nothing at the junction (EC2), and
it reduces the entrance to an \(O(\theta^2)\) bound on the excess
crossings of a maximizer. That bound fails for general partitions (EC3).
Flat interfaces contribute only at third order (EC4), so it is again a
junction count. Separately, angle subadditivity transfers the proved
range: at every \(\rho\in(.8955,1)\), every balanced partition has noise
sensitivity at least \(.9395\) times that of the simplex (EC6).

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

The [two exact designs](THREE_CELL_EDGE_EXACT_ROUNDING.md) construct
integrable densities of mass one, bypassing this lattice limitation.

## An exact crossing identity

LS3 and TR1 are inequalities, and both lose order \(\theta\) at a
junction (TR4). The identity below loses nothing. It holds for every
partition of finite perimeter. It writes the second-order part of
\(N(A)\) as an expected number of excess crossings along a Gaussian
rotation arc.

Let \(X,V\) be independent standard Gaussian vectors in \(\mathbb R^n\)
and \(X_t=X\cos t+V\sin t\). For each \(t\), the pair
\((X_t,\dot X_t)\) is a rotation of \((X,V)\). It is therefore again a
pair of independent standard Gaussian vectors, and \(t\mapsto X_t\) is
stationary. The pair \((X_0,X_\theta)\) has correlation \(\rho\), so
\(N(A)=\mathbb P(\ell(X_0)\ne\ell(X_\theta))\).

Suppose that every cell has finite Gaussian perimeter. Let
\(\Gamma=\bigcup_i\partial^*A_i\) be the union of the reduced boundaries,
with measure-theoretic normal \(\nu\), and put

\[
 \mathcal P_\gamma(A)=\mathcal H^{n-1}_\gamma(\Gamma),\qquad
 J_\theta=\#\{t\in(0,\theta):X_t\in\Gamma\}.
\]

By Federer's theorem (Ambrosio, Fusco and Pallara, Theorem 3.61),
\(\mathcal H^{n-1}\)-almost every point of
\(\partial^*A_i\) has density \(\frac12\) in \(A_i\) and density \(0\),
\(\frac12\) or \(1\) in each other cell. So it lies in exactly one other
reduced boundary. Hence
\(\mathcal P_\gamma(A)=\frac12\sum_i\mathcal P_\gamma(A_i)\) is the
interface perimeter used above, with \(\mathcal P_\gamma(T)=3/(2\sqrt{2\pi})\).

**Proposition (EC1).** Let the cells of \(A\) have finite Gaussian
perimeter, and let \(0<\theta<\pi\).

1. \(\mathbb EJ_\theta=\theta\sqrt{2/\pi}\,\mathcal P_\gamma(A)\).
2. Almost surely, \(\ell(X_0)\ne\ell(X_\theta)\) implies \(J_\theta\ge1\).
3. Consequently

\[
 N(A)=\theta\sqrt{2/\pi}\,\mathcal P_\gamma(A)-\operatorname{Exc}_A(\theta),
 \tag{EC}
\]

where

\[
 \operatorname{Exc}_A(\theta)=\mathbb E\big[J_\theta-1\{\ell(X_0)\ne\ell(X_\theta)\}\big]
 =\mathbb E(J_\theta-1)_++\mathbb P\big(J_\theta\ge1,\ \ell(X_0)=\ell(X_\theta)\big)\ge0 .
\]

*Proof.* 1. Put
\(G(y,w,s)=(y\cos s-w\sin s,\ y\sin s+w\cos s)\). Then
\(G(y,w,s)=(X,V)\) exactly when \(X_s=y\) and \(\dot X_s=w\). So
\(J_\theta(X,V)\) is the number of preimages of \((X,V)\) under \(G\) on
the set \(M=\Gamma\times\mathbb R^n\times(0,\theta)\). By De Giorgi's
structure theorem \(\Gamma\) is countably \((n-1)\)-rectifiable, so \(M\)
is countably \(2n\)-rectifiable. The differential of \(G\) on
\(T_y\Gamma\times\mathbb R^n\times\mathbb R\) is the rotation
\(G(\cdot,\cdot,s)\) composed with
\((\tau,\omega,a)\mapsto(\tau-aw,\ \omega+ay)\). Its Jacobian is the
length of the component of \((-w,y)\) orthogonal to
\(T_y\Gamma\times\mathbb R^n\), namely \(|\langle w,\nu(y)\rangle|\).
The Gaussian density is invariant under the rotation. The area formula
on rectifiable sets therefore gives

\[
 \mathbb EJ_\theta=\int_0^\theta\!\!\int_\Gamma\int_{\mathbb R^n}
   |\langle w,\nu(y)\rangle|\,d\gamma(w)\,d\mathcal H^{n-1}_\gamma(y)\,ds
 =\theta\sqrt{2/\pi}\,\mathcal P_\gamma(A).
\]

2. The function \(u_i(X,V,t)=1_{A_i}(X_t)\) is the composition of
\(1_{A_i\times\mathbb R^n\times\mathbb R}\) with the diffeomorphism
\((X,V,t)\mapsto(X_t,\dot X_t,t)\) of \(\mathbb R^{2n+1}\). It is
therefore locally of bounded variation, and its jump set is the preimage
of \(\partial^*A_i\times\mathbb R^n\times\mathbb R\) up to an
\(\mathcal H^{2n}\)-null set. Slice along the lines \(t\mapsto(X,V,t)\)
([Ambrosio, Fusco and Pallara, Theorems 3.107–3.108](https://djvu.online/file/YKj4359XUuIAE)).
For almost every \((X,V)\), each slice is locally of bounded variation
and jumps exactly at the \(t\) with \(X_t\in\partial^*A_i\). So there are
finitely many hit times in \([0,3\pi]\), and \(\ell(X_t)\) is almost
everywhere constant between consecutive hit times.

For \(s\in(0,2\pi)\), let \(E_s\) be the event that
\(\ell(X_s)\ne\ell(X_{s+\theta})\) and that no hit time lies in
\((s,s+\theta)\). For almost every \((X,V)\), \(E_s\) holds only on a
Lebesgue-null set of \(s\). Indeed, outside the finite set of \(s\) for
which \(s\) or \(s+\theta\) is a hit time, \(s\) and \(s+\theta\) lie in
one gap between hit times. The label is then the same at both, unless
\(s\) or \(s+\theta\) lies in the null set where the label differs from
its constant value on that gap. By stationarity \(\mathbb P(E_s)\) does not depend on
\(s\). By Fubini, \(2\pi\,\mathbb P(E_0)=\mathbb E\,|\{s\in(0,2\pi):E_s\}|=0\).

3. By part 2, \(1\{\ell(X_0)\ne\ell(X_\theta)\}\le1\{J_\theta\ge1\}\)
almost surely. Also \(J_\theta-1\{J_\theta\ge1\}=(J_\theta-1)_+\).
Part 1 gives (EC). \(\square\)

The inequality \(\operatorname{Exc}_A\ge0\) is the first-order upper
bound of the introduction. The identity shows exactly what that bound
discards: arcs that cross the interfaces more than once, or cross and
return, within one noise step. Counting crossings in this way is the
Crofton and Rice method. We make no novelty claim for the identity.

**Proposition (EC2).** Let \(0<\theta<\pi/2\), \(n\ge2\), and let \(T\) be
the simplex partition, times \(\mathbb R^{n-2}\).

1. \(\displaystyle\operatorname{Exc}_T(\theta)=\frac{3\theta}{2\pi}-N(T)
   =\frac{3\theta}{2\pi}-\frac23+\frac3{4\pi^2}\Big[(\pi-\theta)^2
   -\arccos\big(\tfrac12\cos\theta\big)^2\Big]=\beta_3\theta^2+O(\theta^4).\)
2. A balanced partition \(A\) whose cells have finite Gaussian perimeter
   satisfies \(N(A)\ge N(T)\) if and only if

   \[
    \operatorname{Exc}_A(\theta)-\operatorname{Exc}_T(\theta)\le
    \sqrt{2/\pi}\,\theta\big(\mathcal P_\gamma(A)-\mathcal P_\gamma(T)\big).
   \]
3. If \(N(A)\le N(T)\), for example for a balanced maximizer whose cells
   have finite perimeter, then

   \[
    0\le\sqrt{2/\pi}\,\theta\big(\mathcal P_\gamma(A)-\mathcal P_\gamma(T)\big)
    \le\operatorname{Exc}_A(\theta)-\operatorname{Exc}_T(\theta).
   \]
4. If in addition
   \(\operatorname{Exc}_A(\theta)\le\lambda\sqrt{2/\pi}\,\theta
   (\mathcal P_\gamma(A)-\mathcal P_\gamma(T))+K\theta^2\) with
   \(\lambda<1\), then

   \[
    \mathcal P_\gamma(A)-\mathcal P_\gamma(T)\le
    \frac{K\theta^2-\operatorname{Exc}_T(\theta)}{(1-\lambda)\sqrt{2/\pi}\,\theta}
    \le\frac{K\theta}{(1-\lambda)\sqrt{2/\pi}} .
   \]

*Proof.* By EC1(1), \(\theta\sqrt{2/\pi}\,\mathcal P_\gamma(T)=3\theta/(2\pi)\).
Item 1 then follows from (D0) and (D4) of the
[simplex expansion](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex),
since \(\arccos(-\rho)=\pi-\theta\). Items 2–4 rearrange (EC) for \(A\) and
\(T\), using \(\operatorname{Exc}_T>0\) in item 4. The lower bound \(0\) in
item 3 is the Gaussian double-bubble theorem of Milman and Neeman, cited
at TR4, for balanced partitions. \(\square\)

Item 2 is an equivalence, so nothing is lost at the simplex, unlike LS5.
Plurality is stablest at \(\theta\) exactly when item 2 holds for every
balanced partition of finite perimeter. The same algebra with two cells
shows that Borell's theorem at measure \(\frac12\) is equivalent to
\(\operatorname{Exc}_A(\theta)\le\sqrt{2/\pi}\,\theta
(\mathcal P_\gamma(A)-\phi(0))\), since the centred half-space has no
excess crossings (EC4). Item 4 is the linear entrance bound. It needs no
design, no closeness and no balancing repair.

**Proposition (EC3).** For every \(\theta\in(0,\pi/2)\), \(\lambda<1\) and
\(K\), some balanced planar partition with cells of finite perimeter
violates

\[
 \operatorname{Exc}_A(\theta)\le\lambda\sqrt{2/\pi}\,\theta
   \big(\mathcal P_\gamma(A)-\mathcal P_\gamma(T)\big)+K\theta^2 .
\]

So a proof of the hypothesis of EC2(4) must use maximality, or an
equation that maximizers satisfy.

*Proof.* On one arm of \(T\), inside the annulus \(1<|x|<2\), replace
the arm by a sawtooth with \(k\) teeth of width \(1/k\) and height
\(k^{-1/2}\). This adds Gaussian length at least \(ck^{1/2}\) for a
constant \(c>0\), and changes the cells on a set of measure
\(O(k^{-1/2})\). Rotating a ray from the origin by an angle \(\alpha\)
moves mass \(\alpha/(2\pi)\) between its two neighbouring cells and
leaves the perimeter unchanged. Rotating the other two arms by angles
\(O(k^{-1/2})\) therefore restores all three masses. Call the result
\(A^k\). Then \(\sum_i\gamma(A^k_i\triangle T_i)\to0\) and
\(\mathcal P_\gamma(A^k)\to\infty\).

Since \(T_\rho\) is a self-adjoint contraction of \(L^\infty\),
\(|N(A)-N(B)|\le2\sum_i\gamma(A_i\triangle B_i)\). Hence
\(N(A^k)\to N(T)\). By (EC), the inequality for \(A^k\) reads
\((1-\lambda)\theta\sqrt{2/\pi}\,\mathcal P_\gamma(A^k)\le N(A^k)+K\theta^2
-\lambda\theta\sqrt{2/\pi}\,\mathcal P_\gamma(T)\). The right side is
bounded in \(k\) and the left side is not. \(\square\)

**Proposition (EC4).** For the two-cell partition \(\{x_1>c\}\),
\(\{x_1<c\}\) and \(0<\theta<\pi\),

\[
 \operatorname{Exc}(\theta)=\frac1\pi\int_0^\theta
   \Big(e^{-c^2/2}-e^{-c^2/(1+\cos s)}\Big)\,ds
 =\frac{c^2e^{-c^2/2}}{24\pi}\,\theta^3+O(\theta^5).
\]

A centred half-space has no excess crossings, and a flat interface at
distance \(c\) contributes only at third order.

*Proof.* By
[Plackett's identity](https://doi.org/10.1093/biomet/41.3-4.351), the
derivative in the correlation \(r\) of \(\mathbb P(X_1>c,\,Y_1>c)\) is
\(e^{-c^2/(1+r)}/(2\pi\sqrt{1-r^2})\). At \(r=1\) the probability is
\(\bar\Phi(c)\). Hence
\(N=2\mathbb P(X_1>c>Y_1)=2\int_\rho^1e^{-c^2/(1+r)}\,dr/(2\pi\sqrt{1-r^2})\).
Substitute \(r=\cos s\). By EC1(1),
\(\mathbb EJ_\theta=\theta\sqrt{2/\pi}\,\phi(c)=\theta e^{-c^2/2}/\pi\).
The expansion uses \(1/(1+\cos s)=\frac12+s^2/8+O(s^4)\). \(\square\)

By EC2(1), the simplex has excess of order \(\theta^2\), and all of it
comes from its junction. By EC4, a flat interface has excess of order
\(\theta^3\).

**Remark (EC5, heuristic).** The following is a formal expansion, not a
proof. Along a \(C^2\) interface, let \(h\) be the signed distance of
\(X_t\) from the interface. Then
\(h(t)\approx h_0+h_1t+\frac12kt^2\), where \(h_1=\langle\dot X,\nu\rangle\)
is standard normal and \(k=\mathrm{II}(w,w)-\langle x,\nu\rangle\). Here
\(w\) is the tangential velocity and the second fundamental form has
the sign for which a tangent line leaves the interface on the side of \(\nu\).
Two crossings within time \(\theta\) need \(|h_1|<|k|\theta\), and then
the window of starting distances has length of order \(|k|\theta^2\).
Integrating gives the excess density

\[
 \frac{\theta^3}{12\sqrt{2\pi}}\,\mathbb E_w\big[k^2\big]
 \quad\text{per unit of }\mathcal H^{n-1}_\gamma .
\]

This reproduces EC4 at leading order. For the centred unit circle in the plane,
\(k=w^2-1\) and the prediction is \(.04033\,\theta^3\). Quadrature of
the exact \(N\) gives \(\operatorname{Exc}/\theta^3=.04382\), \(.04112\) and \(.04052\) at
\(\theta=.4\), \(.2\) and \(.1\).

For a planar priced winner interface, the formal fixed-point equation
\(\kappa=\langle x,\nu\rangle+\lambda_{ab}+O(\theta)\) with bounded
rescaled prices \(\lambda_{ab}\) gives \(k=\langle x,\nu\rangle(w^2-1)+\lambda_{ab}w^2+O(\theta)\).
The smooth parts would then contribute \(O(\theta^3)\). Junctions
contribute of order \(\theta^2\) each. The fixed-point property alone
does not exclude junctions. The two-label partition \(\{x_1x_2>0\}\) has
\(f_1-f_2=(2\Phi(\rho x_1/\sigma)-1)(2\Phi(\rho x_2/\sigma)-1)\). So it is
a winner fixed point at every \(\rho\), with a four-arm junction at the
origin. Each coordinate sign flips independently with probability
\(\theta/\pi\), and each line is crossed at most once. Hence
\(N=2(\theta/\pi)(1-\theta/\pi)\), which exceeds the half-space value
\(\theta/\pi\), and \(\operatorname{Exc}=2\theta^2/\pi^2\) comes entirely
from the junction. Stability, not only the fixed-point property, has to
enter.

**Proposition (EC6).** Let \(\Theta_0=\arccos(1791/2000)=.46124\), let
\(n\ge2\), and let \(A\) be a balanced partition of \(\mathbb R^n\). Write
\(N_A(\theta)\) and \(N_T(\theta)\) for the noise sensitivities at
\(\rho=\cos\theta\). For \(0<\theta<\Theta_0\) and every integer \(m\) with
\(\Theta_0\le m\theta<\pi/2\),

\[
 N_A(\theta)\ge\frac{N_T(m\theta)}m .
\]

With \(m=\lceil\Theta_0/\theta\rceil\) this gives
\(N_A(\theta)\ge.4486\,\theta\ge.9395\,N_T(\theta)\) and
\(N_A(\theta)\ge N_T(\theta)-.0289\,\theta\). As \(\theta\to0\), the ratio
bound tends to \((2\pi/3)N_T(\Theta_0)/\Theta_0=.9707\).

*Proof.* Along the arc,
\(1\{\ell(X_0)\ne\ell(X_{m\theta})\}\le\sum_{k<m}1\{\ell(X_{k\theta})\ne\ell(X_{(k+1)\theta})\}\).
Take expectations and use stationarity: \(N_A(m\theta)\le mN_A(\theta)\).
Since \(0<\cos(m\theta)\le1791/2000\), the
[unrestricted theorem through .8955](THREE_CELL_D900_BAND_08955.md) gives
\(N_A(m\theta)\ge N_T(m\theta)\).

For the constants, \(m\theta\in[\Theta_0,2\Theta_0)\). By (D3) of the
[simplex expansion](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex),
\(N_T\) is increasing on \((0,\pi/2)\). Indeed, the first line of (D3) is
\((3/(2\pi))(1-\theta/\pi)>0\), and the bracket is positive because
\(\arcsin(\frac12\cos\theta)\le\pi/6\). Hence
\(N_T(\Theta)/\Theta\ge N_T(a)/b\) for \(\Theta\in[a,b]\). Split
\([\Theta_0,2\Theta_0]\) into \(4000\) equal pieces and evaluate (D0) at 40
digits. This gives \(N_T(\Theta)/\Theta\ge.44860\) on the whole interval.
Finally \(N_T(\theta)\le3\theta/(2\pi)\) by EC2(1). The constants follow
from \((2\pi/3)\cdot.44860>.9395\) and \(3/(2\pi)-.44860<.0289\). \(\square\)

Borell's theorem applied to each cell separately gives only the ratio
\(e^{-\Phi^{-1}(2/3)^2/2}=.9114\) as \(\theta\to0\). So EC6 is a genuine
improvement, but it is not optimality. In the form of EC2(2), it says
that every balanced \(A\) of finite perimeter satisfies
\(\operatorname{Exc}_A(\theta)-\operatorname{Exc}_T(\theta)\le\sqrt{2/\pi}\,\theta
(\mathcal P_\gamma(A)-\mathcal P_\gamma(T))+.0289\,\theta\). This is the
form with \(\lambda=1\) and an additive error of order \(\theta\). It bounds
no perimeter and gives no entrance. For a maximizer \(A\) at \(\theta\),
subadditivity and \(N_A(\theta)\le N_T(\theta)\) give
\(N_A(m\theta)-N_T(m\theta)\le mN_T(\theta)-N_T(m\theta)
=\operatorname{Exc}_T(m\theta)-m\operatorname{Exc}_T(\theta)\). That is a
deficit of order \(\Theta_0^2\) at an angle in the proved range. Turning
it into closeness to \(T\) would need a quantitative form of the
uniqueness there.

### A flat noise-scale model (exploratory)

Rescale a neighbourhood of a point \(p\) by \(\theta\). The Gaussian
density becomes the constant \(\phi_2(p)\), the arc becomes the segment
\([y,y+V]\) with \(V\) standard normal in the plane, and the noise of
the scores becomes a standard normal displacement. Let
\(\operatorname{Exc}_F=\int\mathbb E[K-1\{\text{labels of }y,\,y+V\text{ differ}\}]\,dy\),
where \(K\) counts the crossings of the segment. A local feature changes
the length by \(\Delta P_F\) and this flat excess by
\(\Delta\operatorname{Exc}_F\). Heuristically, by (EC), it changes \(N\) by
\(\theta^2\phi_2(p)\sqrt{2/\pi}\,\Delta P_F(1-\lambda_F)\), where

\[
 \lambda_F=\frac{\Delta\operatorname{Exc}_F}{\sqrt{2/\pi}\,\Delta P_F}.
\]

A feature with \(\lambda_F\) near \(1\) is almost free. The hypothesis
of EC2(4) asks, roughly, that the features of a maximizer have
\(\lambda_F\le\lambda<1\).

- **Strip (exact in the flat model).** A strip of a third label of width
  \(w\) inserted along a straight interface has
  \(\Delta\operatorname{Exc}_F=\mathbb E(|Z|-w)_+=2\psi(w)\) per unit
  length, with \(\psi(a)=\phi(a)-a\bar\Phi(a)\). So
  \(\lambda_F=\sqrt{2\pi}\,\psi(w)\), which decreases from \(1\) at
  \(w=0\). The middle label wins on the midline only if
  \(w\ge2\Phi^{-1}(2/3)=.8615\). There \(\lambda_F=.2700\).
- **Tripod.** The scaling of EC2(1) predicts the flat excess
  \(2\pi\beta_3=.1888\) for the tripod. Monte Carlo gives \(.1874\pm.0011\).
- **Island.** A disk of a third label of radius \(r\), centred on a
  straight interface, has \(\Delta P_F=(2\pi-2)r\) and \(\lambda_F=.543\), \(.300\), \(.152\),
  \(.082\) and \(.049\) at \(r=.5\), \(.9\), \(1.5\), \(2.5\) and \(4\), with
  standard errors at most \(.0016\).
- **Centre disk.** Replace the tripod junction by a disk of radius
  \(r\) of one of its labels. Then \(\Delta P_F=(4\pi/3-3)r\). Relative to
  \(2\pi\beta_3\), \(\lambda_F=.99\pm.02\), \(.923\pm.008\), \(.749\pm.005\),
  \(.562\pm.003\) and \(.328\pm.002\) at \(r=.1\), \(.3\), \(.6\), \(1\) and \(2\).

These values come from `explore_three_cell_excess_crossings.py` (modes
`strip`, `tripod 0`, `island 0`, `center 0`, `margin 5` and `disk`). The
Monte Carlo values use \(4\cdot10^7\) segments each and carry standard
errors only.

Shrinking features become almost free, but they also lose their own
score. None of the disks above is a winner configuration. The least
winner margin of the disk label on its boundary is \(-.056\), \(-.136\),
\(-.197\), \(-.218\) and \(-.184\) for the centre disks, and \(-.419\),
\(-.274\) and \(-.162\) for the islands with \(r=.9\), \(1.5\) and
\(2.5\). The data suggest a local form of the missing input: every
noise-scale feature that a winner partition can contain has
\(\lambda_F\) bounded away from \(1\). For the centre disk both
\(1-\lambda_F\) and the winner violation tend to \(0\) as \(r\to0\),
since a triple point is a tie. So such an argument has to use the winner
equation quantitatively, not only its sign.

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
interfaces need no estimate on this route. The [explicit probability designs and balance repair](THREE_CELL_EDGE_EXACT_ROUNDING.md)
realize all three exact marginals and give an \(O(\theta)\) average
relabelling bound. If \(L=(\rho/\sigma)\int(D_\psi)_+\,d\mu_A=O(\theta)\),
one rounding has both distance and perimeter excess \(O(\theta)\).
A compact repair preserves those bounds and makes its masses exact
when the maximizer already has coarse simplex proximity. The
remaining quantitative input is the integrated bound on \(L\).
The inward design has nonpositive correction where the second-largest
score is at least \(1/3\) plus the smallest score, and the correction can
be positive at a score vector with a majority of exactly \(1/2\).
Thus the measure of the strict nonmajority region alone does not
immediately bound this correction. The coarse entrance of the
[unpriced clock](THREE_CELL_NEAR_ONE_UNPRICED_ENTRANCE.md#first-packing-and-ordinary-balanced-rounding)
controls an analogous triple-score region with large constants.

The [rank-based rounding RR1–RR7](THREE_CELL_RANK_ROUNDING.md)
takes a different route to this entrance. When the partition
is competitive at angle \(\theta\le.001\) and its two-step slack
does not exceed the simplex slack, it supplies the balanced
approximation without prior proximity. These hypotheses hold
at a worst disagreement ratio, even when the doubled angle
lies outside the proved intervals. An upper bound on the perimeter
of the original maximizer remains open.

**Route through EC1–EC2.** By EC2(4), the conclusion of the gap follows
from the excess-crossing bound

\[
 \operatorname{Exc}_A(\theta)\le\lambda\sqrt{2/\pi}\,\theta
  \big(\mathcal P_\gamma(A)-\mathcal P_\gamma(T)\big)+K\theta^2,
 \qquad\lambda<1,
\]

for balanced planar maximizers, with explicit \(\lambda\), \(K\) and
\(\theta_0\). This route needs no rounding, design, closeness or
balancing repair. It also loses nothing at the simplex junction, since
EC2(2) is an equivalence. By EC3 the bound is false for general balanced
partitions, so its proof must use maximality or the winner equation. By
EC4 and the heuristic EC5, interfaces of bounded curvature contribute
\(O(\theta^3)\), and each junction contributes order \(\theta^2\). The
open content is therefore the same as on the other routes, in a sharper
form. It is a noise-scale regularity theorem for maximizers, with
curvature bounded away from the junctions up to a set of perimeter
\(O(\theta)\), together with an explicit bound on the weighted number of
junctions. The flat model suggests a local form: noise-scale features of
winner partitions have \(\lambda_F\) bounded away from \(1\).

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
For EC it checks the following:

- the closed form of \(\operatorname{Exc}_T\) from (D0) against an
  independent quadrature over the angle difference of a planar
  correlated pair, its positivity, and \(\operatorname{Exc}_T/\theta^2\to\beta_3\);
- EC1(1) for hyperplanes, through the Rayleigh form of the arc, and for
  centred circles, through the eigenvalues of a \(2\times2\) Wishart
  matrix;
- the identity (EC) for three parallel strips at three parameter sets,
  with \(N\) by bivariate quadrature and the excess counted directly from
  the arc geometry, to \(10^{-12}\);
- Plackett's form in EC4 against direct quadrature, and its third-order
  coefficient;
- the flat strip excess \(2\psi(w)\), the winner width and
  \(\lambda_F=.2700\);
- for EC6, that (D3) is the derivative of (D0) and positive at sample
  points, the bracket \(.44860\) on \(4000\) pieces, the constants
  \(.9395\), \(.0289\) and \(.9707\), and the cellwise Borell ratio
  \(.9114\).

It rejects the crossing constant \(\sqrt{1/\pi}\), counting each
crossing arc once, a second-order coefficient for a flat interface, a
reversed sign of \(\operatorname{Exc}_T\), and a uniform EC6 ratio
\(.97\).
It is a control for the analytic proofs, not part of them. The grid and
Monte Carlo experiments, including the flat-model values and the circle
values in EC5, are exploratory and are not replayed by the checker. No
independent replay, formal verification or external review exists.
