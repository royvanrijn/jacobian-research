# Finite deletion of an isolated part of a label

Write \(s=\sqrt{1-r^2}\), \(e=\sqrt{2(1-r)}\), and use a
balanced planar maximizing partition \(A\). Let \(S\subset A_i\)
be measurable, with \(0<m=\gamma_2(S)<1/3\), and let
\(B=A_i\setminus S\). Define its noisy perimeter and its
interaction with its own label outside \(S\) by
\[
 L=\mathbb P_r(X\in S,Y\notin S),\qquad
 C=\mathbb P_r(X\in S,Y\in B).
\]
The following bound holds whenever \(s\le10^{-10}\), the
Gaussian mismatch of \(A\) to some centered simplex is at most
\(10^{-8}\), \(S\subset B_2\), and \(m\le10^{-18}\):
\[
                L-3C+3\beta_i m\le 10^{23}e m^2.         \tag{FI1}
\]
Here \(\beta\) is the centered score price with
\(U_j-\beta_j\) used in the winner condition. In particular
if \(\beta_i\ge-s\), then \(C>L/6\).

Suppose an annulus \(R_1<|x|<R_2\) is missing label \(i\), with
\(R_2-R_1\ge6s\) and \(R_1\le 2\). Under these hypotheses, if
\(\beta_i\ge-s\) the mass of label \(i\) in \(B_{R_1}\) is
either zero or greater than \(10^{-18}\). It is zero when
\(R_1\le10^{-9}\), since that disk has Gaussian mass below
\(10^{-18}\). This conclusion allows both rival labels to
be arbitrarily mixed throughout the annulus. More generally
it applies to any \(S\subset A_i\cap B_2\) with the same mass
restriction and \(|y-rx|\ge6s\) for almost every
\((x,y)\in S\times (A_i\setminus S)\). A tolerated leakage
in the moat has the same conclusion if its Gaussian mass is
at most \(L/100\).

This rules out a broad missing-label annulus separating a small
nonzero interior mass from its own label's exterior. The conclusion concerns positive enclosed mass within the repair
budget. The price hypothesis follows eventually along near-one
maximizing sequences by the [centered price estimate (EL12)](THREE_CELL_NEAR_ONE_EFFECTIVE_LOCALIZATION.md#quantitative-directional-cut-convergence-and-prices).

## Exact gain, repair, and averaging over the rivals

For \(j\ne i\), recolor all of \(S\) with \(j\) and keep the
other points untouched, obtaining \(A^{(j)}\). Agreement changes
only on the two orders of \(S\times S^c\). Put
\(C_j=\mathbb P_r(X\in S,Y\in A_j)\).
For the priced objective \(F=S_r-2\beta\cdot\boldsymbol\gamma\),
the change is exactly
\[
                F(A^{(j)})-F(A)=2(C_j-C)-2m(\beta_j-\beta_i).
                                                               \tag{FI2}
\]
The two \(C_j\) sum to \(L-C\). Averaging the two expressions in
(FI2), and using centered prices, gives \(L-3C+3\beta_i m\).
This does not assume that either rival dominates near \(S\).

We use the weighted physical part of the
[second-order repair estimate (VN7)](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#price-adjusted-second-order-repair-of-a-microscopic-replacement)
before any midpoint flattening. For this application the relevant
parameters are the actual changed Gaussian mass \(m\) and its
separation from the correcting support. Choose the radius-three
bumps on two reference rays of different types. Their supports have
radius \(1/10\), and thus have distance at least \(9/10\) from
\(B_2\). By the
[Gaussian volume inverse](THREE_CELL_NEAR_ONE_QUANTITATIVE_TRANSVERSALITY.md#explicit-transfer-to-bounded-gaussian-noise-windows)
the mass defect \(\sqrt2m\) is corrected with parameter length
\(\ell\le6\cdot10^5m\le6\cdot10^{-13}\). The original
partition and the recolored partition have identical volume
change under these flows since their changed set is disjoint
from the supports.

For clarity, the weighted second-derivative and mass-repair
bounds of (VN7) give absolute priced cost on the original
stationary \(A\) at most
\((2.2\cdot10^7 e+40|\beta|)\ell^2\).
They apply unchanged to these radius-three bumps, which are
among the original reference bumps. The price norm bound there
is \(|\beta|\le2.56\cdot10^9e\). To transfer the repair cost
to \(A^{(j)}\), the difference of the original and modified
disagreement indicators only matters on pairs with one endpoint
in \(S\) and the other in the correcting support. Use the same
widened conditional law in (VN7). Its mean drift from an endpoint
in \(B_2\) is at most \(4e^2\) and its deviation is at most \(2e\).
Thus the tail probability for separation \(9/10\) is less than
\(\exp(-1/(20e^2))\le e\). The derivative transfer cost is
at most \(12800\ell e m\), with the two ordered endpoint
contributions included. Altogether the cost is less than
\(10^{23}e m^2\). The radius restriction in the microscopic
form of (VN7) was used to ensure the volume inverse is in its
parameter box and the modified region is separated from the
repair fields. Those two conditions have been verified directly
here, and no flattening estimate is invoked.

The repaired competitor is balanced, so the gain (FI2) cannot
exceed this repair cost. Average over the two rivals to get (FI1).

## Relative interaction across a gap

For \(r\ge9/10\), suppose \(S\subset B_M\) and
\(|y-rx|\ge w\) on \(S\times B\). Then
\[
              C\le8\exp(M^2/5-w^2/(6s^2)) L .            \tag{FI3}
\]
Use \(r'=2r^2-1\), the cosine of twice the correlation angle.
The widened deviation is \(s'=2rs\).
Since
\[
 |y-r'x|^2\le2|y-rx|^2+2(r-r')^2M^2,
\]
the ratio \(k_r(y\mid x)/k_{r'}(y\mid x)\) of the physical
conditional densities on the product is at most
\[
 4\exp\left[-(1/2-1/(4r^2))w^2/s^2
               + \frac{(r-r')^2M^2}{4r^2 s^2}\right]
       \le 4\exp(-w^2/(6s^2)+M^2/5).
\]
Indeed \(1/2-1/(4r^2)>1/6\), and
\((r-r')^2/(4r^2 s^2)=(1-r)(2r+1)^2/(4r^2(1+r))<1/5\)
on this interval. In the Gaussian rotation path
\(Z_t=X\cos t+Y_0\sin t\) with independent standard \(X,Y_0\),
any label disagreement between \(Z_0\) and \(Z_{2t}\) has a
disagreement on at least one of the two steps. The binary
perimeters are half the two-direction disagreement probabilities.
Consequently \(L_{r'}(S)\le2L\), proving (FI3). The comparison
is relative to the noisy perimeter of \(S\), even when
\(m/L\) is very large. An exceptional part of \(B\) costs at
most its Gaussian mass in \(C\), by the second marginal.

## Noisy perimeter floor and the relative budget

For \(S\subset B_M\) and \(r\ge9/10\), the elementary lower
bound needed above is
\[
 L\ge \frac{e^{-M^2}}{30}\,m\min(1,s/\sqrt m).              \tag{FI4}
\]
In fact \(|y-rx|^2\le 2|y-x|^2+2(1-r)^2 M^2\). Thus the
conditional density of \(Y\) is at least
\((1/2)e^{-M^2/19}\) times the centered Gaussian kernel of
standard deviation \(s/\sqrt2\) at \(y-x\).
The Gaussian marginal on \(S\) has density at least
\((2\pi)^{-1}e^{-M^2/2}\). The cut of \(S\) for that
translation-invariant kernel is at least the cut of a disk
of the same Euclidean area, by Riesz rearrangement
([Cesaroni and Novaga, Proposition 3.1](https://people.dm.unipi.it/novaga/papers/annalisa/fractionalper.pdf)).
The radial Gaussian kernel is nonnegative, integrable, and
decreasing in radius, as required by that result.

Write \(a=\sqrt{|S|/\pi}\). For a point in the disk's outer
layer of thickness \(\min(a,s/\sqrt2)\), a standard normal
displacement in the outward normal direction of at least one
standard deviation guarantees exit. Its probability is
\(\overline\Phi(1)>3/20\). The layer's fraction of the area
is at least \(\min(1,s/(\sqrt2 a))\). Finally
\(2\pi m\le |S|\le 2\pi e^{M^2/2}m\). Combined with the preceding
density bounds, these give
\[
 L\ge \frac3{80}\exp\left[-(3/4+1/19)M^2\right]
                     m\min(1,s/\sqrt m),
\]
which implies (FI4).

In the stated range \(M=2,\ e\le 2s,\ m\le10^{-18}\), and
\(\max(s,\sqrt m)\le10^{-9}\). Since \(\exp(4)<55\), (FI4) gives
\(s m/L<1650\max(s,\sqrt m)\). Thus the terms
\(10^{23}e m^2\) and \(3s m\) in (FI1) cost less than
\(0.33L\) and \(10^{-5}L\), respectively.
It follows that \(3C>0.66L\), in particular \(C>L/6\).
But \(w=6s\) in (FI3) gives \(C<0.045L\), which is still
less than \(L/6\) even after adding the permitted leakage.
For the annular application, \(x\in B_{R_1},\,y\notin
B_{R_2}\) implies \(|y-rx|\ge R_2-rR_1\ge6s\).


## Auxiliary-coordinate thinning permits a larger island

Under the same coarse and price hypotheses, the conclusion
excluding a \(6s\) moat holds for \(S\subset A_i\cap B_{1/10}\)
up to mass \(m=10^{-3}\). In particular an annulus whose inner
radius is at most \(1/25\) cannot be both missing label \(i\) on
a radial length of \(6s\) and enclose a positive mass of that
label. The improvement uses a higher-dimensional balanced
competitor and does not change the competing label geometry.

Let \(G=\{z>10\}\) in an independent Gaussian coordinate and
put \(\epsilon=\gamma_1(G)\) and \(J=\langle1_G,T_r1_G\rangle\).
Regard \(A\) in three dimensions as a cylinder. The Gaussian
three-cell dimension reduction says that its planar optimum
is also the unrestricted optimum in three dimensions
([Heilman–Tarter, Theorem 1.9](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/three-candidate-plurality-is-stablest-for-small-correlations/2C2143844EB4F92A49B36C33002F4631#sec1-4)).
Recolor only \(S\times G\) from \(i\) to \(j\). Independence
between the spatial and auxiliary Gaussian pairs gives the
exact priced gain
\[
 2\epsilon(C_j-C)-2\epsilon m(\beta_j-\beta_i)
                     -2(\epsilon-J)(m-L).
\]
Indeed the linear score term on the two spatial endpoints
scales by \(\epsilon\), while the self-interaction of the
recolored set scales by \(J\). The correcting fields used in
(FI1) act on the two spatial coordinates and fix \(z\).
The volume inverse for the original cylinder is identical to
the planar inverse. The argument for the cost uses the joint
Gaussian densities of the two physical endpoints and their
unchanged auxiliary-coordinate factor. The remote-crossing
estimate integrates the auxiliary marginal only on its changed
endpoint, giving the factor \(\epsilon\) in the changed mass.
The original cylinder has exactly the original disagreement and
the same stationarity against these physical-coordinate flows.
Thus the proof of (FI1) applies to mass \(\epsilon m\le10^{-18}\)
and yields, after averaging and division by \(\epsilon\),
\[
 L-3C+3\beta_i m
  \le 2\frac{\epsilon-J}{\epsilon}(m-L)
                                 +10^{23}e\epsilon m^2.     \tag{FI5}
\]
Ordinariness and exact balance hold after the correction in
three dimensions, so maximality applies to the actual competitor.

Mills' bounds give
\(\epsilon<10^{-22}\) and \(\phi(10)/\epsilon\le10.1\).
Here \(\phi\) is the standard normal density.
Set \(b=10(1-r)/s\). In the conditional integral for
\(\epsilon-J=\mathbb P_r(X>10,Y\le10)\), substitute
\(u=r(X-10)/s\) and upper-bound the marginal density of \(X\)
by \(\phi(10)\):
\[
 \epsilon-J\le \frac{s\phi(10)}r\int_0^\infty\Phi(b-u)\,du
       =\frac{s\phi(10)}r(\phi(b)+b\Phi(b)).
\]
As \(r>.999\) and \(b<10^{-9}\), this is at most
\(4.1s\epsilon\).

We sharpen the own-cut floor when \(S\subset B_{1/10}\).
Write \(s_0=s/\sqrt{1.01}\) and \(a=\sqrt{|S|/\pi}\).
By
\[
 |y-rx|^2\le1.01|y-x|^2+101(1-r)^2|x|^2,
\]
the conditional density on this support is at least \(0.98\)
times the centered Gaussian kernel of deviation \(s_0\).
The planar marginal lower bound relative to \(|S|/(2\pi)\)
is more than \(0.995\). As in (FI4), use rearrangement to the
disk. For a point at distance \(u\) inward from the disk edge,
an outward normal displacement greater than \(u\) guarantees
exit. If \(a\ge10s_0\), integrate \(0\le u\le2s_0\), where
the radial shell Jacobian is at least \(0.8\) of its boundary
value. Since
\[
 \int_0^2\overline\Phi(v)\,dv
       =\phi(0)-\phi(2)+2\overline\Phi(2)>.38,
\]
the disk cut per unit area is greater than \(2\cdot .8\cdot
.38s_0/a\). The integral estimate follows, for example, from
the lower Mills bound \(\overline\Phi(2)\ge2\phi(2)/5\),
\(\phi(0)>.398\), and \(\phi(2)<.055\).
Use \(a\le\sqrt{2\exp(.005)m}<1.42\sqrt m\) and
\(|S|/(2\pi)\ge m\) to conclude
\[
                           L>.41s\sqrt m .
\]
If \(a<10s_0\), then \(m\le a^2/2<50s^2\). The weaker
bound (FI4) instead gives \(s m/L<8s/.03\).

After imposing \(\beta_i\ge-s\), the price and gate penalties
in (FI5) together are at most \(11.2s m\). In the larger
disk case, the relative total of this term and the repair is
at most
\[
  \frac{11.2\sqrt m+20m^{3/2}}{.41}<.87
                 \qquad(m\le10^{-3}).
\]
Here \(e\le2s\) and \(\epsilon<10^{-22}\). In the smaller
disk case the relative charge is less than
\((11.2+20m)8s/.03<10^{-6}\).
Meanwhile \(M=1/10\) and \(w=6s\) in (FI3) give \(3C/L<.063\),
or less than \(.093\) after permitting leakage mass \(L/100\).
These estimates contradict (FI5) in both cases. Finally,
\(\gamma_2(B_{1/25})\le (1/25)^2/2<10^{-3}\).


## An averaged width floor on physical annuli

Under the same coarse and price hypotheses for each label, every
annulus \([R,R+6s]\) in the range
\[
           \max(27s,\sqrt{14d})\le R\le1/25                       \tag{FI6}
\]
has every label's average circular width above \(1/1300\), with the average
taken against the Gaussian radial law restricted to the annulus.
This verifies label presence uniformly over a physical radial
interval, even when the two rivals have arbitrary geometry. In particular
\(1/2000\le R\le1/25\) satisfies (FI6) under the stated upper
bounds on \(s\) and \(d\).

Indeed take \(S=A_i\cap B_R\). Coarse proximity with mismatch
\(d\le10^{-8}\) gives
\[
 m\ \ge\ \tfrac13(1-e^{-R^2/2})-d
     > R^2/7-d\ \ge\ R^2/14.
\]
Also \(m\le R^2/2\le.0008\). Since \(R\ge27s\), the mass bound
implies \(a\ge R/\sqrt7>10s_0\) in the preceding proof. Then
\(L>.41s\sqrt m>.109sR\).
The Gaussian mass of \([R,R+6s]\) is at most
\(6sR+18s^2\le7sR\).
If the average width there were at most \(1/1300\), the
same-label mass within that annulus would therefore be below
\(L/20\). In (FI5) this mass costs at most \(3L/20\), while
all farther same-label interaction costs less than \(.063L\)
by (FI3). The price, gate and repair ratio at \(m\le.0008\)
is bounded by \((11.2\sqrt{.0008}+20(.0008)^{3/2})/.41<.775\).
These three charges sum to less than \(L\), a contradiction.
This yields a noise-length averaged floor down to the larger of the
noise length and the square root of the macroscopic mismatch, with
the constants in (FI6). Entry below that scale remains open.
