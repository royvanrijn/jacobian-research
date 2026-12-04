# Spatially selective exchange of two Gaussian copies

Let \(a=1_A\) be the labelled indicator vector of a balanced ordinary
partition in \(\mathbb R^d\), where \(d\ge2\). Use two independent
Gaussian blocks \(x,z\), each correlated with its own noisy counterpart
at \(0<r<1\). Write \(D(x,z)=a(x)-a(z)\). For any measurable sign
\(h(x,z)\in\{-1,1\}\) symmetric under exchanging the blocks, define
\[
 c_h(x,z)=\frac{a(x)+a(z)}2+\frac{h(x,z)}2D(x,z).
\]
This is an ordinary balanced partition. The two-block map that
swaps on \(\{h=-1\}\) and keeps the blocks on \(\{h=1\}\) is
a Gaussian-measure-preserving involution. Its first output always
has the original spectrum of label masses.

## Exact exchange energy and finite-head tests

The symmetric and antisymmetric subspaces under swapping are
orthogonal and both are preserved by the Mehler operator on the
two-block Gaussian space. Consequently
\[
 S_r(c_h)=\frac{S_r(A)+1/3}{2}+\frac14 Q_r(hD),\qquad
 Q_r(D)=2(S_r(A)-1/3).                                      \tag{SX1}
\]
Here \(Q_r(g)=\|T_{\sqrt r}g\|_2^2\) uses the space where \(g\)
is defined. In the first formula, the cross-block expectations of
the two original label vectors contribute the constant \(1/3\).
If \(A\) is a global maximizer, all signs \(h\) obey \(Q_r(hD)\le
Q_r(D)\), by dimension reduction and global maximality. If in
addition the swap is compactly supported in the product and
changes labels on positive measure, the inequality is strict
for an actual planar maximizer. In fact any invariant
translation \((u,w)\) would first imply that \(a(x)\) is
invariant under \(u\), by examining both endpoints outside the
compact swap region and using Fubini, so \(u=0\). Iterating any
remaining nonzero auxiliary translation \(w\) would make every
fiber equal to the original \(a(x)\), since large iterates leave
the compact region. This contradicts genuine change. Thus the
lift has active dimension \(2d=4\) for the actual active planar
source, and cannot be a balanced three-cell maximizer.

The kernel on a representative half of each swapped orbit is
the Mehler wedge
\[
 M_r(x,y)M_r(z,w)-M_r(x,w)M_r(z,y).
\]
Its sign is the sign of \((x-z)\cdot(y-w)\), since the ratio of
the two positive factors is
\(\exp(r(x-z)\cdot(y-w)/(1-r^2))\). In particular this is a
spatial test rather than a lookup table on the two labels.

For \(N\ge1\) set \(V_N=\sum_{m=1}^N r^m\Pi_m a\), where
\(\Pi_m\) is the degree-\(m\) Gaussian Hermite projection in
the original space. Put
\[
 I_N=\mathbb E\big[-D(x,z)\cdot(V_N(x)-V_N(z))\big]_+,
 \qquad h_N=\operatorname{sgn}\{D(x,z)\cdot(V_N(x)-V_N(z))\}
\]
giving the sign value one at zero. The expression defining \(h_N\)
is swap-even. In the product space
\(T_r\Pi_{\le N}D=V_N(x)-V_N(z)\).
Expand the squared head energy of \(h_ND=D+(h_N-1)D\).
Its cross term is \(4I_N\) and its squared increment is
\(\|T_{\sqrt r}\Pi_{\le N}[(h_N-1)D]\|_2^2\). Dropping the new
tail in (SX1) gives
\[
 S_r(c_{h_N})-S_r(A)\ \ge\
 I_N+\frac14\|T_{\sqrt r}\Pi_{\le N}[(h_N-1)D]\|_2^2
       -\frac12\sum_{m>N}r^m W_m(A).                         \tag{SX2}
\]
Thus any actual maximizer must bound the inversion term and
its shared squared increment by half of the discarded tail.
This is one necessary condition with flexible exact spatial
probes. It does not assert that this tail can always be overcome.

At a rightmost contact the derivative bound
\(r S'_r(A)\le r S'_r(T)\) supplies a second cap on the
same tail. For instance (SX2) gives the necessary inequality
\[
 2(N+1)I_N
 +\frac{N+1}{2}\|T_{\sqrt r}\Pi_{\le N}[(h_N-1)D]\|_2^2
 +\sum_{m=1}^N m r^m W_m(A)\le r S'_r(T).
\]
Use the Hermite derivative and \(m\ge N+1\) on the tail.
[Rightmost contact derivative](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)

## Centroid inversion and convexity

Write \(B\) for the matrix of row centroids \(b_i=\int x\,1_{A_i}\,d\gamma\).
In independent coordinates \(m=(x+z)/\sqrt2\),
\(v=(x-z)/\sqrt2\), the centroids of \(c_h\) in the \(m\)-block
are \(B/\sqrt2\). Choose \(h=h_1=\operatorname{sgn}(D^{\mathsf T}Bv)\)
as above. In the \(v\)-block they are \(B/\sqrt2+\Delta\), where
\[
 \Delta=\tfrac12\mathbb E[(h-1)D\otimes v],\qquad
 \langle \Delta,B\rangle=\mathbb E(-D^{\mathsf T}Bv)_+.
\]
It follows exactly that
\[
 W_1(c_h)-W_1(A)
   =\mathbb E\big[(b_{a(z)}-b_{a(x)})\cdot(x-z)\big]_+
          +\|\Delta\|_F^2.                                 \tag{SX3}
\]
The term \(b_{a(x)}\) denotes the centroid of the label at \(x\).
The universal balanced three-cell first-moment maximum therefore
bounds the whole right side by \(W_1(T)-W_1(A)\). At an actual
maximizer the \(N=1\) case of (SX2) also bounds it by
\(\frac1{2r}\sum_{m\ge2}r^mW_m(A)\).

If the pair inversions all vanish and the centroid matrix has rank
two on the centered label plane, then \(A\) is convex up to null
sets. Indeed, for each pair \(i,j\), Fubini gives
\[
 \operatorname{ess\,inf}_{x\in A_i}(b_i-b_j)\cdot x
   \ \ge\ \operatorname{ess\,sup}_{z\in A_j}(b_i-b_j)\cdot z .
\]
Choose a separating constant between the two quantities. They
are finite whenever a finite separator is needed, since each
cell has positive measure and the coordinate in question is
finite everywhere. Rank two ensures every \(b_i-b_j\) is nonzero.
The intersection of the two assigned comparison halfspaces
contains \(A_i\). Outside \(A_i\) it meets the other cells only
on the selected hyperplanes, which are Gaussian null, so it
equals \(A_i\) up to null sets. In particular every actual
nonsimplex maximizer has strict centroid gain in (SX3), by full
centroid rank and convex-maximizer rigidity. This conclusion
alone does not control its higher Hermite loss.

On a compact interior correlation band, the inversion term in
(SX3) has a common positive lower bound over actual nonsimplex
maximizers whenever this class is nonempty. Align the active
planes and use strong compactness of maximizers. A subsequential
limit cannot be the simplex by uniform strict local comparison.
The centroids converge by Cauchy–Schwarz. The inversion
expectations also converge, since the labels on the two
independent copies converge in probability and the integrand
is bounded by a fixed constant times \(|x|+|z|\). Zero inversion
at the limit would contradict convex-maximizer rigidity. This
gives a uniform first-degree saving on the actual class, whose
size still has to be compared with the possible higher-degree
loss.
[Strong compactness and uniform local comparison](POSITIVE_CORRELATION_CONTINUATION.md)

## Small inversion implies proximity to a balanced affine fan

Assume the centered row centroid matrix \(B\) has rank two.
Orient its edges cyclically and write \(d_{ij}=b_i-b_j\).
Let \(I_{ij}\) be the contribution to the inversion in (SX3)
from the ordered label pair \(i,j\), and set
\[
 \varepsilon_{ij}=\left(\frac{I_{ij}}
                            {\sqrt{2\pi}|d_{ij}|}\right)^{1/3}.
\]
This notation uses just one orientation of each pair. The
opposite orientation has the same value.

Choose a threshold \(c_{ij}\) so the masses of
\(A_i\cap\{d_{ij}\cdot x<c_{ij}\}\) and
\(A_j\cap\{d_{ij}\cdot x>c_{ij}\}\) agree. Continuity and
the endpoint masses \(1/3\) give such a threshold.
Write \(e\) for the common error mass on this edge.
The one-dimensional projected density is bounded by
\(1/(\sqrt{2\pi}|d_{ij}|)\). Among all measures with this
density cap and mass \(e\) on a half-line, the smallest
first moment about its edge is \(\sqrt{2\pi}|d_{ij}|e^2/2\),
by packing at the edge. Restrict the inversion integral
to the product of the two error sets. Its cost is at least
\(\sqrt{2\pi}|d_{ij}|e^3\), so \(e\le\varepsilon_{ij}\).
At the threshold the projected union of \(A_i,A_j\) on
the lower side has mass \(1/3\). Adding the third label
shows that \(|c_{ij}|\le a|d_{ij}|\) for \(a=\Phi^{-1}(2/3)\).

Put \(C=c_{12}+c_{23}+c_{31}\). Take \(L\) to be the map
on the centroid plane with rows \(d_{12},d_{23}\), let
\(s_{\min}\) be its least singular value, and put
\[
 R_0=\frac{a}{s_{\min}}
        \left(\sqrt{|d_{12}|^2+|d_{23}|^2}+
                      \sum_{ij}|d_{ij}|\right).
\]
Here and below the sums are over the three cyclic edges.
If \(C>0\), the region where all three adjusted oriented
differences \(d_{ij}\cdot x-c_{ij}\) are negative is a triangle
in the projected variables of area \(C^2/2\). Equivalently
its first two negative differences have absolute values
whose sum is less than \(C\). If \(C<0\), the same assertion
holds with all signs reversed and \(|C|\) in place of \(C\).
At every point of this region at least one of the chosen
halfspace comparisons is violated by the assigned label.
The region therefore has mass at most \(2\sum_{ij}\varepsilon_{ij}\).
Its inverse image in the centroid plane has radius at most
\(R_0\) and area \(C^2/(2|\det L|)\). The Gaussian density
lower bound on that ball gives
\[
 |C|\le
  \left(8\pi|\det L| e^{R_0^2/2}
                        \sum_{ij}\varepsilon_{ij}\right)^{1/2}.
                                                               \tag{SX4}
\]

Change only \(c_{31}\) by subtracting \(C\). The three thresholds
now sum to zero, so they are differences of three prices, and
the pointwise winner of the affine scores \(b_i\cdot x-\beta_i\)
defines a convex fan \(Y\). It differs from \(A\) only in the
original comparison error sets or the adjusted strip on the
third edge. Writing \(\gamma(A\ne Y)\) for label disagreement,
\[
 \gamma(A\ne Y)\le
       2\sum_{ij}\varepsilon_{ij}
                   +\frac{|C|}{\sqrt{2\pi}|d_{31}|}.
\]
The three prices can be adjusted to give exact measure \(1/3\)
for each label. Minimize
\(\mathbb E\max_i (b_i\cdot X-\beta_i)+\sum_i\beta_i/3\)
on the centered price plane. This continuous convex objective
is coercive since it is at least \(-\min_i\beta_i\), and it
is differentiable because all tie planes are Gaussian null.
The minimizing prices give the required masses.

Under any such price adjustment a genuine transfer of a
point from one label to another goes strictly from higher to
lower price increment. The mass flows between the three
labels therefore have no directed cycle. Decompose them into
paths from net sources to net sinks. Each path uses at most
two edges, so their total flow is at most twice the total
positive excess mass of \(Y\). This is at most
\(2\gamma(A\ne Y)\), since \(A\) is balanced. Thus the
rebalanced fan differs from \(A\) on mass at most
\[
    3\left(2\sum_{ij}\varepsilon_{ij}
                   +\frac{|C|}{\sqrt{2\pi}|d_{31}|}\right).
\]
Together with (SX2), this relates a finite-degree exchange
test at a maximizing partition to an explicit affine
approximation, using its actual centroid geometry.

## Complementary exchanges with the simplex at a tie

Suppose \(A\) and \(T\) are both balanced planar global maximizers
at \(r\), with \(T\) the simplex. Take independent Gaussian
blocks \(x,z\), put \(a=1_A(x)\), \(b=1_T(z)\), \(D=a-b\), and
take any measurable sign \(h(x,z)\) satisfying
\(\mathbb E[hD]=0\). The complementary ordinary outputs
\[
 c_+=\frac{a+b+hD}{2},\qquad c_-=\frac{a+b-hD}{2}
\]
are both exactly balanced. Their combined stability changes by
\[
 S_r(c_+)+S_r(c_-)-S_r(A)-S_r(T)
       =\tfrac12\big[Q_r(hD)-Q_r(D)\big].                   \tag{SX5}
\]
This follows by expanding the two squares so the mixed terms
cancel. In this construction the sign can depend asymmetrically
on the two sources.

The change in (SX5) is strictly negative unless the two outputs
are the original two source labels in a fixed order, up to null
sets. Indeed, equality would make both outputs global maximizers
by dimension reduction and feasibility. Each would have a
two-dimensional active subspace. Call these \(U,V\), and let
\(E,F\) denote the two original planes, with the simplex on \(F\).
View the bounded indicator vectors as tempered distributions.
The Fourier transform of the sum \(a+b=c_++c_-\) is supported
on \(U\cup V\), since each summand on the right is invariant
in the directions perpendicular to its active plane.

A planar simplex cell is an invertible linear image of the
positive quadrant. Its indicator has full distributional
Fourier support on the plane. For the quadrant, applying the
two coordinate derivatives gives the point mass at zero.
After Fourier transform this says that multiplying the
transform by the product of the two linear frequency
coordinates gives a nonzero constant, which has full support.
Consequently the Fourier support of \(a+b\) contains \(F\):
at every nonzero frequency on \(F\) the contribution from
\(a\) is absent and the lifted simplex has full support there.
Thus \(F\) lies in \(U\cup V\), which forces it to equal one
of \(U,V\). After exchanging outputs assume \(U=F\).

It follows that \(c_-(x,z)=a(x)+b(z)-c_+(z)\).
An invariant translation \((u,w)\) of \(c_-\) makes
\(a(x+u)-a(x)\) constant almost everywhere in \(x\), by Fubini
and the displayed separation. Iteration and boundedness
force the constant to vanish. Applying the same argument
for every multiple of the translation shows that \(u\)
belongs to the invariant directions of \(A\), hence \(u=0\)
by full active rank. The two-dimensional invariant subspace of
\(c_-\) therefore equals \(F\), so \(c_-\) depends only on
\(x\). The separated sums then show \(c_-=a+\kappa\) and
\(c_+=b-\kappa\) for a constant vector \(\kappa\). Balance
gives \(\kappa=0\). This proves strictness for every genuine
complementary exchange.

A finite priced test follows without a restriction on geometric
support. Put \(s_N=D\cdot T_r\Pi_{\le N}D\), with the projection
on the two-block space, and define
\[
 I_N^{A,T}=\min_{p\in\mathbf1^\perp}
                       \mathbb E[-s_N+p\cdot D]_+ .
\]
Equivalently minimize \(\mathbb E|s_N-p\cdot D|\), because
\(\mathbb E D=0\). This objective is coercive on the
centered price plane since each ordered label pair in the two
independent sources has probability \(1/9\).
At a minimizing price, the convex subgradient equation gives
a sign \(h\) equal to \(\operatorname{sgn}(s_N-p\cdot D)\)
at all nonzero values with \(\mathbb E[hD]=0\).
On its zero set the subgradient initially takes values in
\([-1,1]\). For each of the finitely many values of \(D\),
preserve its mean on that set by choosing a subset of the
required measure and replacing the value by a sign. This
uses atomlessness and preserves the subgradient condition.
The head cross term is then \(4I_N^{A,T}\) in the difference
of the squared norms in (SX5). Dropping the new tail and
using that the two inputs occupy independent coordinate blocks
gives the necessary condition
\[
 I_N^{A,T}
 +\tfrac14\|T_{\sqrt r}\Pi_{\le N}[(h-1)D]\|_2^2
       \le \tfrac14\sum_{m>N}r^m[W_m(A)+W_m(T)].              \tag{SX6}
\]
The right side now uses one completely known spectrum.
A strict violation tests two balanced ordinary competitors
at once.

## A winner-stationary fixture with an improving swap

Take the balanced radial partition whose cuts in \(t=|x|^2/2\)
are \(a=\log(3/2)\) and \(b=\log 3\). On two independent copies
choose the larger radial label when \(x_1-z_1>0\), and the smaller
label when \(x_1-z_1<0\), placing them via the symmetric swap
test. Equivalently
\[
 hD=\operatorname{sgn}(x_1-z_1)
       (e_{\max\{a(x),a(z)\}}-e_{\min\{a(x),a(z)\}}).
\]
Here \(a(x),a(z)\) in the max and min are the ordered labels,
not the cut radius. Its first moment in \(v_1\) at the outer label
is \(\tfrac12\mathbb E[|v_1|1_{\{\text{exactly one outer label}\}}]\),
strictly positive. The original source has zero first Hermite
weight by central symmetry. Hence the ordinary exchange improves
its stability for every sufficiently small positive \(r\), since
the original nonconstant spectrum starts at degree two.

For the same small correlations the source satisfies the exact
priced winner equation. Let \(F(u,v)\) be the conditional CDF
of \(t(Y)\le v\) at \(t(X)=u\). Choose prices \(p_1=0\),
\(p_0=2F(a,a)-F(a,b)\), \(p_2=1-2F(b,b)+F(b,a)\).
These give adjacent ties at their occupied cut radii. Since under
Gaussian smoothing the first nonconstant radial Hermite mode is
\(1-t\) of degree two, the coefficients of \(r^2\) in these two
prices are respectively
\[
    \frac{(4a-b)(1-a)}3,\qquad \frac{2(a-b)(1-b)}3 .
\]
Both are positive. These expansions also follow directly by
expanding the radial kernel at \(r=0\). Thus the prices are
strictly between zero and one for sufficiently small \(r>0\).

Whenever both prices lie in \((0,1)\), the winner equation follows
at any positive correlation. The conditional kernel in \(u,v\)
has increasing likelihood ratio in \(v\) as \(u\) increases.
After removing positive separate factors its density is
\(I_0(\lambda\sqrt{uv})\) for \(\lambda>0\), and its strict
\(2\times2\) minors follow by multiplying the power series with
all positive coefficients and grouping the distinct powers.
The adjusted \(0,1\) score difference is the conditional integral
of a function positive for \(v<a\) and negative for \(v>a\).
For \(1,2\), the same holds with the cut at \(b\). An increasing
likelihood ratio transfers either exact zero into a positive
value at smaller \(u\) and a negative one at larger \(u\):
subtract from the density ratio its value at the relevant cut
to see the strict sign. These two comparisons prove the labelled
winner equation through all three radial intervals.

## Directed comparison at \(3/4\)

Write \(t=|x|^2/2\). The radial conditional CDF is a Poisson
mixture with mean \(r^2t/(1-r^2)\). The \(k\)-th summand
uses a Gamma shape \(k+1\) CDF at the requested radial cutoff
divided by \(1-r^2\). Retain \(k=0,\ldots,30\) and bound
the remaining Poisson mass by a geometric series using the
ratio \(r^2t/[32(1-r^2)]\). The directed checker bounds the
two nonzero prices in \((.068,.069)\) and \((.018,.019)\).
The likelihood ratio argument therefore verifies the winner
equations at this rate.

For the exchange calculation, write a planar point as \((s,y)\)
and integrate the normalized Hermite polynomial \(h_j(y)\)
over the three ring sections at each \(s\). The sections are
differences of intervals \([-v,v]\), with
\(v=\sqrt{(2a-s^2)_+}\) or \(\sqrt{(2b-s^2)_+}\). The primitive
for degree zero is \(2\Phi(v)-1\). For positive even degree \(j\)
it is \(-2\phi(v)h_{j-1}(v)/\sqrt j\), by differentiating
the normalized Hermite density. The odd degrees vanish.
Multiplying by the appropriate polynomial in \(s\) and by
\(\phi(s)\) gives the one-block projected Hermite integrands.

In the two-block Hermite integral, use all indices through total
degree seven. The sign of \(s-s'\) is fixed on each pair of
distinct grid panels. Sums of panel enclosures therefore
give their contribution without further integration. Charge
a same-panel term by the product of the absolute integral
bounds there. Outside \([-8,8]^2\) in the two projected
coordinates the Cauchy–Schwarz error for any ordered
label pair and any two normalized probes is at most
\(2\sqrt{\Pr(|Z|>8)}\), where \(Z\) is standard normal.
Antisymmetry exchanges the two Hermite multi-indices.
Simultaneous reflection of the two first coordinates gives
zero whenever the total order is even.

The source is radial, so degree \(2n\) has just the three
normalized Laguerre coefficients obtained from the primitive
\(\int_0^x L_n(t)e^{-t}\,dt=e^{-x}(L_{n-1}(x)-L_n(x))\)
for \(n\ge1\). Evaluate this through \(n=24\) and bound the
remaining energy by \(2r^{50}/3\) from Parseval. The
directed degree-seven exchange energy exceeds \(0.32735091\).
The source energy above \(1/3\) is below \(0.162478956\).
Equation (SX1) gives a strict improvement exceeding
\(59/100000\). Restricting the swap to both block radii at
most five changes the constructed partition on mass at
most \(2e^{-25/2}\). The union bound at the two noise
endpoints still leaves an improvement exceeding
\(57/100000\) for the compact swap.

Replay the directed comparison from the repository root.

    .venv/bin/python research/plurality-stability/check_three_cell_selective_block_exchange.py

## Numerical checks on other partitions

A paired scrambled Sobol calculation uses eight replicates
of \(2^{19}\) correlated Gaussian pairs in the lifted space.
For the partition that reflects the simplex label across its
first bisector inside the unit disk, the centroid-guided swap
gains approximately \(0.00737\) at \(r=.79\) and \(0.00135\)
at \(r=.90\). The replicate standard error at \(r=.90\) is
approximately \(0.000094\). At \(r=.95\) the same swap has
estimated gain \(-0.00440\). The exact centroid directions
for this source scale the coordinate perpendicular to the
reflection axis by \(1-2\Pr(\operatorname{Gamma}(3/2,1)<1/2)\).
The other coordinate keeps its simplex value, by the first
radial tilt.

The same scan found no gain for the disk with a sign-split
exterior or the doubled-sector partition at the tested rates
\(.75,.79,.85,.90,.95\), using the two stated fixed probes.
The swap fixes the simplex itself on almost every pair.
These experiments test particular selections of \(h\) and
give no exclusion of any hypothetical right contact.
[Paired numerical experiment](explore_three_cell_selective_block_exchange.py)
