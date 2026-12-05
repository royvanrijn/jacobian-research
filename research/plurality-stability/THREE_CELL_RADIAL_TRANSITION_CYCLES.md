# Acyclic radial transitions at high correlation

Fix \(22/25\le r<1\), put \(\sigma=\sqrt{1-r^2}\), and consider an
ordinary planar three-label Gaussian partition \(A\). Let \(F^{i,j}_R\)
be the two-label template with label \(i\) inside the centered disk of
radius \(R\) and label \(j\) outside. For an observation \(x\), let \(Y_x=r x+\sigma Z\) with \(Z\sim\gamma_2\).
Given a preferred label \(b\in\{i,j\}\), charge only the one-sided
template leakage
\[
 e_{R;i,j}^{b}(x)=
   \Pr\{F^{i,j}_R(Y_x)=b,\ A(Y_x)\ne b\}.
\]
The partition is unrestricted on the other side of the template wall.

Declare a directed edge between the labels when there is a
positive-Gaussian-measure set of witnesses of one of these types.

| Radius \(R\) | Assigned label at \(x\) | Range of \(|x|\) | Edge |
|---|---|---|---|
| \(R\ge2\) | \(j\) | \(R\le |x|\le R+\sigma^2/128\) | \(j\to i\) |
| \(0<R\le1/3\) | \(i\) | \(R-\sigma^2/128\le |x|\le R\) | \(i\to j\) |

In both cases require \(e_{R;i,j}^{b}(x)\le \sigma/128\), where \(b\) is the target of the edge.
The radii, pair labels and angular locations can differ among edges.

The graph of all such edges is acyclic for every volume-constrained
global maximizer. For an arbitrary partition with a
directed cycle of length \(k\), let \(m>0\) be the smallest Gaussian mass
of the chosen witness sets around that cycle. An ordinary competitor
with the same label masses has stability larger by more than
\(km\sigma/16\). In particular the statement applies with exact
three-way balance.

For a geometric version of the source condition, put
\[
 L_\sigma=\sqrt{2\log(256/\sigma)}.
\]
It suffices that the Lebesgue area on the preferred template side
missing its preferred label in \(B_{\sigma L_\sigma}(rx)\) be at most
\(\pi\sigma^3/128\). The conditional Gaussian tail on the complement
is \(\sigma/256\), and the area inside the ball costs at most
\(\sigma/256\) under the density bound \(1/(2\pi\sigma^2)\).
This gives a direct criterion for local circular walls, including
the case of different angular patches or different radii.
The same criterion applies to templates centered at a point \(rp\)
if the ranges in the table are measured by \(|x-p|\).

## Drift of a circular comparison wall

At an observation of radius \(R\), rotate coordinates and put
\[
 P(R)=\Pr\{(rR+\sigma Z_1)^2+\sigma^2Z_2^2\le R^2\},
 \qquad
 A_R=\frac{(1-r)R}{\sigma}=\frac{\sigma R}{1+r}.
\]
The components \(Z_1,Z_2\) are independent standard normals.
We will use
\[
 P(R)>\tfrac12+\sigma/8\quad(R\ge2),\qquad
 P(R)<\tfrac12-\sigma/32\quad(0<R\le1/3).
 \tag{RD1}
\]

For the first inequality it suffices to take \(R=2\). The
Gaussian probability is that of a disk in the \(Z\)-plane with
center \((-rR/\sigma,0)\) and radius \(R/\sigma\). These disks are
nested as \(R\) increases because the center speed is less than
the radius speed. On \(|Z_2|\le R/\sigma\), the estimate
\(\sqrt{R^2-\sigma^2 Z_2^2}\ge R-\sigma^2 Z_2^2/R\) gives the
following lower bound on the conditional upper endpoint of \(Z_1\):
\[
 A_R-\sigma Z_2^2/R.
\]
The lower endpoint of \(Z_1\) is at most \(-rR/\sigma\). Thus the
probability of the interval is bounded below by the difference
of the two corresponding Gaussian cumulative probabilities.
Using the bound \(\sup\phi<2/5\) on the normal density gives
\[
 P(R)\ge \Phi(A_R)-\frac{2\sigma}{5R}
                 -2\Phi(-R/\sigma)-\Phi(-rR/\sigma).
 \tag{RD2}
\]
Indeed, integrate the linear lower estimate in \(Z_2^2\) on the
allowed set, extend its negative contribution to all \(Z_2\),
and bound the omitted probability and the lower endpoint
separately as in (RD2).

Here \(\sigma<12/25\). At \(R=2\), we have
\(\sigma\le A_2<13/25\), and \(\phi(13/25)>17/50\). The Mills
bound \(\Phi(-u)\le \phi(u)/u\) and \(\phi(11/3)<1/2000\) give
\[
 2\Phi(-2/\sigma)+\Phi(-2r/\sigma)
 \le \frac{\sigma}{2000}\left(1+\frac{25}{44}\right)
 < \frac{\sigma}{1000}.
\]
For this estimate both \(2/\sigma\) and \(2r/\sigma\) exceed
\(11/3\). Integrating the density lower bound on \([0,A_2]\) in
(RD2) yields \(P(2)>\tfrac12+(139/1000)\sigma\), which proves
the first inequality.

For \(0<R\le1/3\), put \(b=\sigma/(2R)\). Use instead
\(\sqrt{R^2-\sigma^2 Z_2^2}\le R-\sigma^2 Z_2^2/(2R)\) to bound
\[
 P(R)\le\mathbb E\Phi(A_R-bZ_2^2).
\]
When \(|Z_2|>R/\sigma\) the disk probability is zero, so the same
upper bound applies there. We have
\[
 0\le A_R\le \frac3{25}b,\qquad A_R<\frac{87}{1000},
 \qquad b\ge \frac32\sigma .
\]
On \(|Z_2|\ge1\) the decrement from \(\Phi(A_R)\) is at least
\(\phi(1)\min(b,1)\) by integration on the interval with
endpoints \(A_R-\min(b,1)\) and \(A_R\).
Since \(2\Phi(-1)>31/100\) and \(\phi(1)>6/25\),
\[
 P(R)\le \tfrac12+\tfrac25 A_R-\tfrac{186}{2500}\min(b,1).
\]
For \(b\le1\) the difference from \(1/2\) is at most
\(-(.0744-.048)b=-.0264b<-\sigma/32\).
For \(b\ge1\) it is smaller than
\(.4(.087)-.0744=-.0396<-\sigma/32\).
This proves (RD1).

The elementary numerical comparisons above can be checked with rational
bounds \(25/8<\pi<22/7\). The density inequalities at \(13/25\) and
1 follow by the degree-three alternating lower polynomial for
\(e^{-t}\) at their squared half-arguments. For \(\phi(11/3)\)
use the degree-sixteen lower Taylor sum for \(e^{121/18}\),
which exceeds 800. For \(2\Phi(-1)\), integrate the upper
polynomial \(1-t^2/2+t^4/8\) from 0 to 1 in the normal cumulative
probability.

## A balanced finite change

Write \(U_i=T_r1_{A_i}\). The template reference contrast at its
boundary is \(2P(R)-1\) for the inward label and its negative
for the outward label. In the first row the inward reference
advantage is greater than \(\sigma/4\). In the second row the
outward reference advantage is greater than \(\sigma/16\).
Convolution of a contrast in \([-1,1]\) has gradient norm at
most \((r/\sigma)\sqrt{2/\pi}<1/\sigma\), by the conditional
Gaussian derivative in each unit direction. Moving the
observation from the reference circle costs at most
\(\sigma/128\) in the contrast. Outside the preferred template side the reference contrast
is \(-1\),
so it can only increase when replacing the reference labels by the
actual labels. Inside that side it can decrease by at most two on
the leakage set. Thus the loss is at most
\(2 e_{R;i,j}^b(x)\le\sigma/64\).
Consequently every directed edge \(a\to b\) satisfies
\[
                   U_b(x)-U_a(x)>\sigma/32
 \quad\text{on its chosen witness set}.
 \tag{RD3}
\]
The shifted-center version works because the conditional mean
moves from \(rR x/|x|\) to \(rp+rR(x-p)/|x-p|\), and the
reference disk moves by \(rp\).

For an actual maximizer the adjusted winner inequality at \(x\)
gives \(\beta_b-\beta_a\ge U_b(x)-U_a(x)>\sigma/32\).
Thus the same global label prices form a strict order on this
transition graph. A directed cycle is impossible.

For the direct competitor proof, choose witness subsets of Gaussian
mass \(m\) for the edges of a simple cycle. The subsets are disjoint
because their assigned labels are the distinct vertices of the cycle.
Change each selected point from its current label to the next label
of the cycle. Every label keeps its mass. With \(f=1_A\) the
indicator vector and \(\delta=f_{\rm new}-f\), the change of
stability is exactly
\[
 2\langle \delta,T_r f\rangle+\langle \delta,T_r\delta\rangle.
\]
The square term is nonnegative by the positive OU multipliers.
Bound the linear term using (RD3) on the selected subsets to
obtain the stated strict gain. This proof works also for
nonstationary partitions. The local assumptions can hold on
arbitrarily shaped observation sets of positive measure.

As examples, a radial island with two clean radial faces of
opposite label changes at radii both at least 2 gives a two-cycle.
The analogous two-cycle occurs when both clean faces have radii
at most \(1/3\). Clean faces with the same inward and outward
labels in the small and large radial regimes also give a two-cycle.
These conclusions require the stated noise-scale source fits.
The estimates leave open whether every nonsimplex maximizer
exhibits one of these cycles or satisfies another comparable
condition linking its inner and outer profiles.

## The separating radius and the exact test at other radii

At every fixed \(0<r<1\), the nested disks defining \(P(R)\) are
strictly increasing in Gaussian measure from zero to one as \(R\)
runs from zero to infinity. Strictness follows because the increase
in disk radius exceeds the distance the centers move. Continuity
follows by dominated convergence at the circle boundaries, and the
limit at infinity follows from the inscribed disk about zero of
radius \((1-r)R/\sigma\). There is thus exactly one radius \(R_c(r)\)
with \(P(R_c)=1/2\).

At each other radius put \(\delta_R=|2P(R)-1|>0\). Use an inward
preferred label for \(R>R_c(r)\) and an outward preferred label for
\(0<R<R_c(r)\). For receivers assigned the other label on its
side of the template wall, allow radial distance at most
\(\sigma\delta_R/4\) from the circle and one-sided source leakage
at most \(\delta_R/8\). The same score argument gives a strict
gain greater than \(\delta_R/2\) in the unadjusted score of the
preferred label over the assigned one. The graph of all those
edges is acyclic at any actual maximizer. A cycle in an arbitrary
partition admits the same balanced finite change, with stability
gain larger than \(m\sum_e\delta_{R_e}\). The explicit constants
above avoid evaluating \(P(R)\) on the two indicated radius ranges.

The separating radius has the expansion
\[
 R_c(r)=1+\frac{\sigma^2}{12}+O(\sigma^4)\qquad(r\uparrow1).
 \tag{RD4}
\]
To see this, condition on \(Z_2=z\). For \(R\in[1/2,2]\),
the part with \(|z|>\sigma^{-1/4}\) has probability smaller than
every fixed power of \(\sigma\), by Mills. On the remaining set
and for small enough \(\sigma\), the lower \(Z_1\) endpoint is
at most \(-rR/\sigma\) and its Gaussian lower tail is uniformly
exponentially small in \(1/\sigma^2\). The upper endpoint is
\[
\begin{aligned}
 L_+(z)&=\frac{\sqrt{R^2-\sigma^2z^2}-rR}{\sigma}\\
 &=\sigma\left(\frac R2-\frac{z^2}{2R}\right)
   +\sigma^3\left(\frac R8-\frac{z^4}{8R^3}\right)
   +O\!\left(\sigma^5(1+|z|^6)\right).
\end{aligned}
\]
Use the Taylor remainder for the square root on \([0,1/2]\)
and \(1/(1+r)=1/2+\sigma^2/8+O(\sigma^4)\).
Uniformly on the truncation region
\(|L_+(z)|\le C\sigma(1+z^2)\), so the remainder after the cubic
term in the expansion of \(\Phi(L_+)\) integrates to \(O(\sigma^5)\).
Replacing \(L_+^3\) by the cube of its linear term also has integrated
error \(O(\sigma^5)\), by the Gaussian polynomial moments.
Extending the polynomial integrals back to all \(z\) costs a
superpolynomially small error. Hence uniformly on \(R\in[1/2,2]\),
\[
 \frac{P(R)-1/2}{\phi(0)\sigma}
 = \frac{R-R^{-1}}2
   +\sigma^2\left[
     \frac R8-\frac{3}{8R^3}
        -\frac16\mathbb E\left(\frac R2-\frac{Z_2^2}{2R}\right)^3
                \right]+O(\sigma^4).
\]
The leading function has its only zero at 1, with derivative one
there. For small \(\sigma\), the strict signs at \(R=1/2,2\)
place the unique \(R_c\) in that interval. Substituting \(R_c\)
first gives \(R_c-1=O(\sigma^2)\). The bracket at \(R=1\) is
\(-1/12\), using \(\mathbb E(1-Z_2^2)^3=-8\). Substituting
again proves (RD4).
