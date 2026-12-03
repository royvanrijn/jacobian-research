# Coarse near-one localization by packing three-score mixing regions

Write \(e=\sqrt{2(1-\rho)}\) and
\(d(A,T)=\gamma_2\{A\ne T\}\) for labeled partitions. For every
balanced planar maximizer and \(0<e\le10^{-1200}\),
\[
 \inf_{T\ {\rm centered\ simplex}}d(A,T)\le 10^5 e^{1/4}.       \tag{PSR1}
\]
In particular \(e\le10^{-5552}\) gives mismatch at most
\(10^{-1383}\). This uses the exact midpoint-smoothed score
perimeter and a geometric packing estimate for the region where
all three conditional masses are appreciable.

## Packing the three-score region

Use (UR6) with \(p=8\) initially, so the hypotheses of (JD1) and
(MF8) concerning coarse label distance hold. Write
\(10^{-(n+1)}<e\le10^{-n}\), \(n\ge1200\). Set
\[
 M=10(n+1),\quad \alpha=1/100,\quad \xi=10^{-17},\quad
 S_0=10^{174},\quad L=4(n+1),\quad \ell_0=10^{-86}/(M+4).
\]
At every center in \(B_M\) and scale \(eS_0\le t\le\ell_0\),
(MF1) and (MF8) give a constant phase, a binary affine halfplane
or a regular tripod \(Y\) on \(B_{16t}\), with area mismatch
less than \(\xi t^2\). Indeed use observation scale \(16t\)
and tolerance parameter \(\epsilon=\xi/256\) in (MF1).
Its \(\lambda=\epsilon^2/(2\cdot10^{20})\) exceeds
\(10^{-60}\); \(e/(16t)\le (16S_0)^{-1}\) and
\(16(4.56\cdot10^{10}+67(M+3))K^2\ell_0<10^{-67}\).
The physical size guards in (MF8) hold with center bound \(M+2\).

If \(z\) in \(B_{2t}\) about this center is an actual winner
of label \(i\), then \(z\) is within \(\alpha t\) of the closure
of \(Y_i\). Otherwise \(Y_i\) misses \(B_{\alpha t}(z)\), while
(JD1) gives at least \(9\cdot10^{-13}\alpha^2t^2>\xi t^2\)
of \(A_i\) in that ball. The (JD1) radius guards follow from
\(t\ge eS_0\), \(t\le\ell_0\), and the center bound \(M+2\).
A point within distance \(b\) of all three phases of a regular
tripod is within \(2b\) of its apex: a direction from the apex
has angular distance at least \(30^\circ\) from at least one
sector, so the distance to that sector is at least half the
radius.

Take \(s=\sqrt\rho\), \(h=e/\sqrt2\), \(u_i=T_s1_{A_i}\),
and \(\eta=e^4\). If \(\min_i u_i(x)>\eta\), each label
has an actual winner within distance \(hL\le eL\) of \(sx\),
by the planar Gaussian tail \(\exp(-L^2/2)<10^{-4(n+1)}<\eta\)
and the winner characterization almost everywhere. Consider
the centers \(sx\) for such \(x\) in \(B_M\), and put
\(a=e\max(S_0,L/\alpha)\). Two centers cannot have
separation \(t\in[a,\ell_0]\). At that scale the fitted
model about the first center must have all three labels, and
both centers must lie within \(2\alpha t\) of each phase.
Both therefore lie within \(4\alpha t\) of the same apex,
contradicting \(8\alpha<1\). Here \(a\le\ell_0\).
Take a maximal \(\ell_0\)-separated set of centers. There
are at most \(4(M+1)^2/\ell_0^2\), by disjoint disks of
radius \(\ell_0/2\), and the radius-\(a\) disks around them
cover the centers under consideration. Since \(s^2\ge1/2\),
Gaussian mass in the original coordinates is at most the
scaled area divided by \(2\pi\). Using
\(a\le10^{175}(n+1)e\), this proves
\[
 \gamma_2\{\min_i u_i>\eta,\ |x|\le M\}
 \le 10^{527}(n+1)^6 e^2.                                  \tag{PSR2}
\]
The remaining mass outside \(B_M\) is at most \(e^3\).
[Initial localization](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md#explicit-input-and-example-for-gaussian-maximizers)
· [Phase density](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md#effective-phase-density-and-bounded-triple-uniqueness)
· [Explicit mesoscopic fitting](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)

## Sharp rounding away from the packed region

Use \(F\) and \(v_i=F(u_i)\) from (CSP1). Write
\(a_i=(v_i-F(\eta))_+\), \(Z=\sum_i a_i\), and \(q_i=a_i/Z\).
Here \(Z\ge1/4\), since \(F(1/3)\ge3/10\) and
\(\sup F'\le6/5\) and \(F(1/2)=1/2\). Round \(q\) by the common exponential
clocks of (CSP5). Its expected perimeter is bounded by the
(CSP5) integral, with \(v_i\) there replaced by \(q_i\).
For the clipped fields, apply the coarea calculation first
with the positive Lipschitz fields \((a_i+\zeta)/(Z+3\zeta)\)
and then let \(\zeta\downarrow0\).
Pointwise selections converge almost everywhere in the clock
and spatial variables. Lower semicontinuity of weighted
perimeter and domination of the integral by a constant
times \(\sum|\nabla a_i|\) give the bound.

For two active labels \(i,j\), one has \(Z\ge1-4\eta\)
by \(F(p)+F(1-p)=1\) and the Lipschitz bound on \(F\).
The clock perimeter density is \(|\nabla q_i|\). Its
upper bound is
\[
 \frac{|\nabla v_i|+|\nabla v_j|}{2Z}
       +\frac{|\nabla v_i+\nabla v_j|}{2Z}.
\]
Indeed \(\nabla q_i=((1-q_i)\nabla v_i-q_i\nabla v_j)/Z\),
and the difference between its numerator and
\((\nabla v_i-\nabla v_j)/2\) is
\((1/2-q_i)(\nabla v_i+\nabla v_j)\).
For \(I=\phi\circ\Phi^{-1}\), one has \(|F''|I\le1\).
This follows by differentiating
\(F'(\Phi(z))=\sqrt2\int_0^1 e^{-z^2v^2/2}/(1+v^2)\,dv\)
and using \(|zv|e^{-z^2v^2/2}\le1\).
On \(q\in[u_i,1-u_j]\), concavity gives
\(I(q)\ge I(u_i)(1-q)/(1-u_i)\ge I(u_i)/2\),
using \(u_j\ge u_k\) for the inactive label \(k\).
By symmetry of \(F'\),
\[
 |F'(u_i)-F'(u_j)|I(u_i)\le2\eta,\qquad
 |\nabla v_i+\nabla v_j|
 \le(s/h)\bigl(2\eta+(6/5) I(u_k)\bigr).
\]
The conditional centroid bound and Cauchy–Schwarz give
\(I(u_k)\le\sqrt{\eta}\). Thus the binary cost is at most
\((1+8\eta)(|\nabla v_i|+|\nabla v_j|)/2+10e\).
A single active label costs zero. On the triple region, the
clock cost is at most \(\sum|\nabla q_i|\le
(2/Z)\sum|\nabla v_i|\le40/e\), using \(s/h\le2/e\)
and \(I\le1/2\).

Consequently for the unbalanced rounded partition \(B_0\),
\[
 {\mathbb E}P_\gamma(B_0)
 \le (1+8\eta)\mathcal P_F(A)+10e
                      +(40/e)\gamma_2\{\min u_i>\eta\}.
\]
By (CSP1), maximality, and the union bound on the three rays of
the simplex, \(N_\rho(A)\le(3/\pi)\arcsin(e/2)\). The elementary
inequalities \(s\le\sqrt{1-e^2/4}\) and
\(\arcsin z\le z/\sqrt{1-z^2}\) give
\(\mathcal P_F(A)\le P_\gamma(T)=3/(2\sqrt{2\pi})\).
It follows from (PSR2) that the expected perimeter excess is
at most \(10^{530}(n+1)^6e\le \sqrt e\).
[Exact smoothed perimeter and clock rounding](THREE_CELL_SMOOTHED_SCORE_PENALTY.md)

## Balance and localization

Since \(1-q_i\le5(1-u_i)\), the mismatch
\(\Delta=d(A,B_0)\) satisfies \(\mathbb E\Delta\le5N_s(A)\le5e\).
The event \(\Delta\le1/12\) has probability at least \(1-60e\).
For each such outcome the square repair in (EL4) gives an ordinary
balanced \(B\) with \(d(A,B)\le2\Delta\) and
\(P_\gamma(B)\le P_\gamma(B_0)+34\sqrt\Delta\). Apply the quadratic Gaussian three-bubble bound (PSR3) below.
Taking the conditional
expectation of the resulting deterministic distance bound
only requires measurability of \(\Delta\) and \(P_\gamma(B_0)\).
The conditional mean of \(\Delta\) is at most \(10e\), and
that of the nonnegative upper bound
\(P_\gamma(B_0)-P_\gamma(T)+34\sqrt\Delta\) is at most
\(120\sqrt e\). Indeed the perimeter excess on the bad event is at
least \(-P_\gamma(T)>-1\), so conditioning increases its upper bound
to at most \(2\sqrt e+120e\). Jensen's inequality and the triangle inequality give
\(d(A,\operatorname{Orb}T)\le20e+\sqrt{120\cdot10^7}\,e^{1/4}
<10^5 e^{1/4}\), as claimed.
[Square repair and perimeter stability](THREE_CELL_NEAR_ONE_EFFECTIVE_LOCALIZATION.md)
· [Heilman, Theorem 1.6](https://arxiv.org/abs/1901.03934)
· [Exact scalar replay](check_three_cell_packed_score_rounding.py)

## Quadratic Gaussian three-bubble stability

For any ordinary balanced planar partition \(B\),
\[
 P_\gamma(B)-P_\gamma(T)
       \ge10^{-7}d(B,\operatorname{Orb}T)^2.                    \tag{PSR3}
\]
To deduce this form of stability from Heilman's Theorem 1.6,
put \(c=3/(2\sqrt{2\pi})\), \(G=c^2-W_1(B)\) and
\(\beta=\sqrt{W_1(B)}\), where \(c^2=W_1(T)\).
For \(\beta>0\), normalize the centroid columns by \(\beta\).
The three resulting vectors have sum zero and squared norm
sum one. If \(\ell_e\) are the three pairwise distances,
then \(\sum_e\ell_e^2=3\). The expected maximum of their
Gaussian linear scores is \(c\sum_e\ell_e/3\).
Indeed the angular integral of the support function of
their triangle equals its perimeter. The mean radius for
the planar Gaussian is \(\sqrt{\pi/2}\).
The expectation of the score assigned by \(B\) is \(\beta\),
so \(\beta\le c\sum_e\ell_e/3\le c\). This proves \(G\ge0\),
including \(\beta=0\).

For \(G\le10^{-4}\), one has \(\beta>0\) and
\(\sum_e(\ell_e-1)^2\le6(1-\beta/c)\le24G\).
In particular all \(\ell_e\) are between \(0.95\) and \(1.05\).
Let \(P\) be the orthogonal projection onto the centered
label plane. Double centering the difference of the
squared-distance matrices bounds the Frobenius difference
of the normalized Gram matrix from \(P/2\) by
\(\sqrt{24G}(2.05)/\sqrt2\le8\sqrt G\).
The least eigenvalue on the label plane is at least \(0.42\).
Taking the polar factors to align the normalized centroid
matrices, their Frobenius difference is bounded by the same
\(8\sqrt G\) since
\(\sqrt{0.42}+\sqrt{0.5}>1\). This uses the eigenvalue
formula for square roots against the scalar matrix \(P/2\)
on the centered label plane.

The conical winners of the normalized centroid scores
differ from \(B\) in mass at most \(2G/t+3t\) for any
\(t>0\). A mismatch of score regret at least \(t\) costs
\(t\) in the expected regret, which is at most \(c-\beta\le2G\).
The other mismatches lie in one of the three pairwise
Gaussian score strips of probability at most \(t\), using
\(2\phi(0)/0.95<1\). Their conical winners differ from those
of the aligned simplex on a set of mass at most
\(3\cdot8\sqrt{2G}\le36\sqrt G\). In fact each disagreement
requires two opposite signs of a pair score. Its Gaussian
mass is the angle between the unit pair directions divided
by \(\pi\), at most half their chord distance, in turn at
most the unnormalized pair-vector distance since the
reference pair has length one.
Take \(t=\sqrt G\), with \(t\downarrow0\) if \(G=0\).
For \(G>10^{-4}\), the trivial mismatch bound of one suffices.
Together these estimates give
\(d(B,\operatorname{Orb}T)\le 100\sqrt G\).

At mass \(1/3\) the reference displacement in Heilman's
Theorem 1.6 vanishes and its displayed constant is \(1/300\).
Converting the sum of cell boundary measures to counting
each interface once with the planar Gaussian density gives
at least \(G/600\). This implies (PSR3).
[Heilman, Theorem 1.6](https://arxiv.org/html/1901.03934)

## Weighted translation repair

The square repair above can be replaced by a single translated clock
realization. For every actual balanced planar maximizer and
\(0<e\le10^{-1200}\), the improved estimate is
\[
           d(A,\operatorname{Orb}T)\le 10^{280}e^{99/200}.
                                                                  \tag{PSR4}
\]
In particular, \(e\le10^{-3360}\) suffices for mismatch \(10^{-1383}\).

Write \(P_*=\mathcal P_\gamma(T)\), let \(B_0\) be the clipped clock
realization used above, and let \(\Delta=d(A,B_0)\). For every such
realization of finite perimeter the unequal-mass perimeter profile gives
\[
                     \mathcal P_\gamma(B_0)\ge P_*-200\Delta .
                                                                  \tag{PSR5}
\]
In fact its volume vector differs from the balanced vector by Euclidean
norm at most \(\sqrt2\Delta\). If \(\Delta\le1/200\), the Gaussian mass
map of \(T+z\) realizes these volumes at some \(|z|\le10\Delta\).
Use the same inverse-derivative and Hessian bounds as in (CSP11)
with \(T\) as the partition being translated and the volume vector of
\(B_0\) as the target. For \(\Delta\le1/200\) the contraction stays in
\(B_{1/16}\), since \(4\sqrt2\Delta+(\sqrt2/4)/16<1/16\). The
Gaussian multi-bubble theorem gives
\(\mathcal P_\gamma(B_0)\ge\mathcal P_\gamma(T+z)\) at those volumes.
Put \(W(r)=(r+1/16)\exp(r/16)\). The mean-value bound for a translation's
density factor gives
\(\mathcal P_\gamma(T+z)\ge P_*-|z|\int W\,d\mathcal P_\gamma(T)\).
The integral is below \(4\) by integrating on the three rays, using
\(W(r)\le2(1+r)\exp(r^2/16)\).
For \(\Delta>1/200\) the lower bound (PSR5) follows from
\(P_*<1\). This establishes (PSR5) for every outcome.
[Milman–Neeman, Theorems 1.1–1.2](https://arxiv.org/html/1805.10961v3)
· [Mass translation and weighted repair (CSP11)](THREE_CELL_SMOOTHED_SCORE_PENALTY.md#exact-balance-by-translation-under-coarse-localization)

For \(10^{-(n+1)}<e\le10^{-n}\), \(n\ge1200\), put
\(K_n=10^{530}(n+1)^6\). The same clipped clock estimates before
balancing give
\(\mathbb E\Delta\le5e\) and \(\mathbb E\mathcal P_\gamma(B_0)
\le P_*+K_n e<2\).
They also bound the expected perimeter density by \(40/e\)
pointwise. This follows on each binary or triple region from
the bound \(\sum|\nabla q_i|\le(2/Z)\sum|\nabla v_i|\) used
above and is valid for weighted integrals by exhaustion.
Therefore, with \(R=4\sqrt{n+1}\) and \(P_W=\int W\,d\mathcal P_\gamma(B_0)\),
\[
 \mathbb E P_W\le 2W(R)+\frac{40}{e}
                         \int_{|x|>R} W(|x|)\,d\gamma_2
                  \le3\cdot10^{n/100}.
\]
Indeed \(W(r)\le\exp(r^2/8)\) for \(r\ge4\), by the value
and the logarithmic derivative at and above four. Thus the tail
integral is at most \((4/3)\exp(-6(n+1))\).
Also \(R/16\le n/100\) and \(R+1/16\le5(n+1)\le10^{n/200}\),
and \(\exp(2)<10\), so \(W(R)\le10^{n/100}\).

Apply Markov's inequality to the three nonnegative variables
\(\Delta,\ \mathcal P_\gamma(B_0)-P_*+200\Delta,\ P_W\).
There is a common realization with
\[
  \Delta\le20e,\qquad
  \mathcal P_\gamma(B_0)-P_*+200\Delta\le8K_n e,\qquad
  P_W\le12\cdot10^{n/100}.
\]
Each threshold is at least four times the corresponding expectation.
Apply (CSP11) to this realization using the initial coarse alignment
\(d(A,T)\le10^{-8}\), and translate it by \(|z|\le10\Delta\) to obtain
a balanced \(B\). The perimeter repair costs at most \(10\Delta P_W\).
The label mismatch from the translation is at most \(32|z|P_W\)
by the interface sweep bound, using
\(\exp(r/16)\le16W(r)\) and allowing both changed indicators.
Since \(8K_n\le10^{538+n/100}\) and
\(10^{n/100}e\le e^{99/100}\), these bounds imply
\[
 \mathcal P_\gamma(B)-P_*\le10^{539}e^{99/100},\qquad
 d(A,B)\le10^5e^{99/100}.
\]
Here the polynomial bound for \(K_n\) follows at \(n=1200\)
and then from \(((n+2)/(n+1))^{600}<10\).
Using (PSR3) on the balanced \(B\) proves (PSR4).
[Exact scalar checks](check_three_cell_packed_weighted_rounding.py)
