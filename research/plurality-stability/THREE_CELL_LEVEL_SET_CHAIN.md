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

## Checks

`check_three_cell_level_set_chain.py` evaluates the closed forms of LS4 in
mpmath at 40 digits. It covers the integral in part 1 and the half-space
equality, in both its substituted and level-set forms, at five angles. It
also samples the monotonicity used in LS2. It rejects a wrong profile
argument, a dropped factor \(\frac12\), and monotonicity beyond \(s=1\).
It is a control for the analytic proofs, not part of them. The grid
experiment is exploratory and is not replayed by the checker. No
independent replay, formal verification or external review exists.
