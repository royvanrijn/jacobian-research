# A sliding radial barrier for nearby balanced score winners

Let \(A\) be an ordinary balanced planar partition that wins for
the adjusted scores \(T_r1_{A_i}-\beta_i\). Align \(T\) by its
centroid matrix as in (B12) and write \(D=\gamma_2(A\ne T)\),
\(\sigma=\sqrt{1-r^2}\) and \(U_{ij}=T_r1_{T_i}-T_r1_{T_j}\).
This note reduces the near-simplex branch of such winners to one
explicit inequality (WB) for the exact simplex scores. The reduction
is proved. The inequality is only sampled in floating point.

**Theorem WB.** Suppose (WB) below holds for every correlation in
the band at the listed parameters. Then every balanced score winner
\(A\ne T\) with \(D\le D_0\) satisfies \(S_r(A)<S_r(T)\).

| Band | \(D_0\) | Barrier \(\Lambda(s)\) | \(r_B\) | \(R_c\) | \(R'\) | Least sampled margin of (WB) |
|---|---:|---|---:|---:|---:|---:|
| \([0.90,0.91]\) | \(8\cdot10^{-7}\) | \(c(s-2)\) | \(3\) | \(19\) | \(25\) | \(8.3\cdot10^{-5}\) |
| \([0.90,0.95]\) | \(3\cdot10^{-8}\) | \(c(s-2)(1+s/6)\) | \(3\) | \(31\) | \(40\) | \(3.4\cdot10^{-6}\) |

The constant \(c\) is fixed by
\(\Lambda(R_c)=(1-10^{-4})\,[2\Phi(0.9h/\sqrt{0.19})-1]\),
with \(h=1/200\) and \(h=21/10000\) as in (STP1). If (WB) is
certified, the mismatch range improves on the directed winner
basin (SWE), which reaches \(10^{-42}\) on the first band and
\(10^{-98}\) on \([0.91,0.95]\), and on the measurable basin (DT3).
It does not reach the thick-transfer branch
\(D\le1.5\cdot10^{-5}\) left by (STP1).
[Shallow core comparison](THREE_CELL_SHALLOW_TRANSFER_RIGIDITY.md)
· [Shell envelope](THREE_CELL_SHALLOW_WINNER_ENVELOPE.md)
· [Balanced winner depth](THREE_CELL_BALANCED_WINNER_DEPTH.md)

## The barrier inequality

Label the reference cells \(a=\{0\le\arg y<120^\circ\}\),
\(b=\{-120^\circ\le\arg y<0\}\) and \(c\) the remaining sector.
For a target \(b'\in\{b,c\}\) let \(c'\) be the third label and put
\[
 w_\lambda(y)=2\,1\{y\in T_a,\ U_{ab'}(y)\le\lambda(y)\}
 +1\{y\in T_a,\ U_{ac'}(y)\le\lambda(y)<U_{ab'}(y)\}
 +1\{y\in T_{c'},\ U_{c'b'}(y)\le\lambda(y)\}.
\]
For \(\mu\ge1\) let \(\lambda_\mu(y)=G_0(|y|)\) for \(|y|<r_B\),
\(\lambda_\mu(y)=\mu\Lambda(|y|)\) for \(r_B\le|y|\le R'\), and
\(\lambda_\mu=+\infty\) beyond \(R'\), where
\(G_0(s)=D_0[P+e^{s^2/2}/(1-r^2)]\) with \(P=16\) on the first band
and \(P=26\) on the second. The inequality is
\[
 U_{ab'}(x)-PD_0-\mathbb E\,w_{\lambda_\mu}(rx+\sigma Z)>0,
 \qquad \mu=\frac{U_{ab'}(x)}{\Lambda(|x|)},
 \tag{WB}
\]
for all \(x\in T_a\) with \(0\le\arg x\le60^\circ\),
\(r_B\le|x|\le R'\) and \(U_{ab'}(x)\ge\Lambda(|x|)\), and both
targets \(b'\). Here \(Z\) is a standard planar Gaussian. By the
reflection in the bisector of \(T_a\) and the rotations of the
simplex, these two targets on this half-sector represent all six
ordered transfer types on the whole annulus.

## WB1. A maximum principle for the score ratio

Put \(e_i=1_{A_i}-1_{T_i}\). At a point of \(T_a\cap A_{b'}\) the
winner rule gives
\[
 U_{ab'}(x)\le\beta_a-\beta_{b'}+T_r(e_{b'}-e_a)(x)
           \le PD+T_r(e_{b'}-e_a)(x),
\]
by (BW2). Pointwise, \(e_{b'}-e_a\) equals \(2\) on
\(T_a\cap A_{b'}\), \(1\) on \(T_a\cap A_{c'}\) and on
\(T_{c'}\cap A_{b'}\), and is nonpositive elsewhere. The same
winner rule with (BW1) bounds every transfer gap in \(B_{r_B}\) by
\(G_0\), for every \(D\le D_0\).

Let \(\mu_*\) be the essential supremum of
\(U_{ij}(x)/\Lambda(|x|)\) over ordered transfers \(x\in T_i\cap
A_j\) with \(r_B\le|x|\le R'\). It is finite because
\(\Lambda\ge\Lambda(r_B)>0\) there. Suppose \(\mu_*>1\). Choose
transfer points \(x_n\) at which the winner rule holds, all of one
ordered type after passing to a subsequence, with ratios tending to
\(\mu_*\). Every transfer in the window of \(x_n\) has the weight and
gap bound encoded in \(w_{\lambda_{\mu_*}}\), up to a null set. Hence
\[
 U_{ab'}(x_n)\le PD_0+\mathbb E\,w_{\lambda_{\mu_*}}(rx_n+\sigma Z)
\]
after the symmetry reduction. The right side is continuous in \(x\)
because Gaussian translation is continuous in \(L^1\). A limit
point \(\bar x\) of the bounded sequence satisfies the same
inequality and has ratio \(\mu_*\). In particular
\(U_{ab'}(\bar x)\ge\Lambda(|\bar x|)\), and \(\bar x\) is not on
the reference ray where \(U_{ab'}\) vanishes. This contradicts (WB)
at \(\bar x\). Therefore \(\mu_*\le1\), so every transfer in the
annulus satisfies \(U_{ij}(x)\le\Lambda(|x|)\).

The mechanism is a strict supersolution. The kernel looks from \(x\)
toward \(rx\), and the ratio \(\Lambda(r s)/\Lambda(s)\) stays
below \(r\) when \(z_1>0\). A level of the score gap at the
maximizing point is therefore not reproduced by the allowed sets
in its window. The bending scale \(k=6\) in
\((s-z_1)(1+s/k)\) gives \(\Lambda(rs)/\Lambda(s)\approx0.906\) at
\(s=40\) and \(r=0.95\), against \(0.947\) for the linear barrier.
This matters for large \(\mu\), where a deep cross transfer next to
another ray has gap at least about \(1/2\).

## WB2. From the barrier to the shallow depth

Let \(x\in T_i\) be a transfer with \(2\le|x|\le R_c\) and pair
depth \(t\). If \(t\ge1/10\), the lower bound
\(U_{ij}\ge[\Phi(2rt/\sigma)-1/2]/2\) of (BW) exceeds \(0.08\).
If \(h\le t<1/10\), then \(z\ge\sqrt{4-1/100}\), and (BW) gives
\[
 U_{ij}(x)\ge\Phi(rz/\sigma)\,[2\Phi(rt/\sigma)-1]
 >(1-10^{-4})\,[2\Phi(0.9h/\sqrt{0.19})-1]=\Lambda(R_c).
\]
Both floors also exceed \(G_0(r_B)\). By WB1 and the inner
bound, every transfer gap on \(B_{R_c}\setminus B_2\) is at most
\(\max(\Lambda(R_c),G_0(r_B))\). Hence every transfer there has
depth below \(h\). In \(B_2\) the depth is below \(128D<h\) by (BW).
All core transfers in \(B_{R_c}\) are then shallow, and (STP1)
gives \(S_r(A)<S_r(T)\). This proves Theorem WB from (WB).
[Directed depth conversion](check_three_cell_winner_barrier.py)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_winner_barrier.py
~~~

## Numerical behaviour (exploratory)

The explorer evaluates (WB) in floating point with exact simplex
scores from Owen's \(T\). It samples \(40\) radii, depths from the
barrier level to \(|x|\sin60^\circ\), both targets and the listed
correlations. The window integral uses \(101\) tangential Gaussian
cells. In the normal direction it inserts the arm crossings and
bisects every change of weight, charging the larger weight to the
bracket. This is not an enclosure and proves nothing.

| Preset | Correlations | Least sampled margin | Location |
|---|---|---:|---|
| first band, linear | \(0.90,\ 0.905,\ 0.91\) | \(9.49,\ 8.89,\ 8.30\cdot10^{-5}\) | \(a\to b\) at \(\mu=1\), \(|x|\approx5.76\) |
| second band, bent | \(0.90,\ 0.925,\ 0.95\) | \(9.1,\ 6.2,\ 3.4\cdot10^{-6}\) | \(a\to b\) at \(\mu=1\), \(|x|\approx3.7\)–\(4.2\) |
| second band, linear (rejected) | \(0.925,\ 0.95\) | \(-0.019,\ -0.055\) | \(a\to c\) at \(|x|=40\), \(\mu\approx180\) |
| second band, \(k=2\), \(D_0=10^{-7}\) (rejected) | \(0.95\) | \(-2.7\cdot10^{-5}\) | \(a\to b\) at \(|x|=3\), \(\mu=1\) |
| first band, \(z_1=0\) (rejected) | \(0.90\) | \(-9.1\cdot10^{-3}\) | \(a\to c\) at \(|x|\approx4.6\), \(\mu\approx420\) |

At \(\mu=1\) near a ray the margin agrees with the first-order
supersolution defect. For the linear barrier it is about
\(c z_1(1-r)/r-PD_0\). For the bent barrier the relative defect
\(1-\mathbb E\Lambda(|rx+\sigma Z|)/(r\Lambda(|x|))\) stays near
\(r(1-r)\) at large radius instead of decaying like \(1/|x|\).
The linear barrier fails on the second band because
\(\Lambda(rR')/\Lambda(R')\) approaches \(0.95\). Without the offset
\(z_1\), the ratio \(\Lambda(rs)/\Lambda(s)\) equals \(r\), and a deep
cross transfer already violates (WB) near \(|x|=4.6\).
[Exploratory scan](explore_three_cell_winner_barrier.py)

~~~sh
.venv/bin/python research/plurality-stability/explore_three_cell_winner_barrier.py band1
.venv/bin/python research/plurality-stability/explore_three_cell_winner_barrier.py band2
~~~

## What remains

Certifying (WB) would prove Theorem WB. A directed proof can bound
the same-pair allowed set by the depth floor of (BW) and the
reflection bound \(U_{ab}\le2\Phi(rt/\sigma)-1\). That reduces the
main term to one tangential Gaussian integral of normal-CDF
differences, monotone in the tangential variable. The other rays,
the junction ball and the exterior of \(B_{R'}\) enter as Gaussian
tails. The relative margin near \(\mu=1\) is about one percent at
the outer radius for the linear barrier. This sets the cell sizes
in radius, depth ratio and correlation. Larger \(D_0\) is limited by
the price term \(PD_0\) and by the inner bound \(G_0\) near \(r_B\).
