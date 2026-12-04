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
