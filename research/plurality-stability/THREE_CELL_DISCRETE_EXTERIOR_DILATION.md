# Discrete dilation forces a simplex exterior

Fix \(0<r<1\). Suppose a balanced planar Gaussian noise-stability
maximizer \(A\) satisfies \(1_A(rx)=1_A(x)\) almost everywhere outside
a disk, with all labels identified. Then \(A\) agrees almost everywhere
outside a disk with the centered three-sector regular simplex.

The conicality step applies more generally to any ordinary planar
adjusted-score winner \(A\) with locally finite perimeter. Set
\(\sigma^2=1-r^2\), \(f_n(x)=1_A(r^{-n}x)\), and \(h_n=\sigma r^{n-1}\).
If \(f\) is an ordinary \(r\)-invariant model of locally finite
perimeter off the origin and
\[
  \|f_n-f\|_{L^1(K)}=o(h_n^2)
  \quad\text{for every compact }K\subset\mathbb R^2\setminus\{0\},
  \tag{DC1}
\]
then \(f\) is continuously conical. Exact exterior invariance defines
such an \(f\) by repeating one sufficiently late fundamental annulus.
On each fixed compact off the origin \(f_n=f\) almost everywhere for
all sufficiently large \(n\). The model has locally finite perimeter
by dilation from that of \(A\), including at the annular seams where
it agrees with a dilation of \(A\).
[Local planar interface length](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#polynomial-growth-of-the-network)

## Stationarity of the fixed model

Write \(P_h=G_h*\) for convolution by the Gaussian density of
standard deviation \(h\) on the plane. The adjusted scores of \(A\)
at \(r^{-n}x\) are \(P_{h_n}f_{n-1}(x)-\beta\).
At almost every two-label reduced interface of \(f_n\), both
adjacent labels have positive density and their scores tie
by continuity and the winner rule. Their outer normals are
opposite. Gauss–Green on the three cells gives, for every smooth
vector field \(X\) compactly supported off the origin,
\[
  \sum_i\int f_{n,i}\operatorname{div}
             \bigl[X(P_{h_n}f_{n-1,i}-\beta_i)\bigr]\,dx=0 .
  \tag{DC2}
\]
This volume identity requires no uniform perimeter bound on \(f_n\).

Replace \(f_n\) and then \(f_{n-1}\) by \(f\) in (DC2).
The first error is bounded by
\(C_X(1+h_n^{-1})\|f_n-f\|_{L^1(K)}\), where \(K\) is a compact
neighborhood of the support of \(X\) off zero. For the second error
truncate the source to a slightly larger compact neighborhood \(K'\)
off zero. The Gaussian derivative has \(L^1\) norm \(O(h_n^{-1})\).
The second error is at most
\(C_X(1+h_n^{-1})\|f_{n-1}-f\|_{L^1(K')}\) plus
\(O_X(\exp(-c_X/h_n^2))\) for some \(c_X>0\), by the fixed
separation between \(K\) and the complement of \(K'\).
Both errors are \(o(h_n)\) by (DC1), since \(h_{n-1}=h_n/r\).
Consequently
\[
  \sum_i\int f_i\operatorname{div}
                    \bigl[X(P_{h_n}f_i-\beta_i)\bigr]\,dx=o(h_n).
  \tag{DC3}
\]
At a reduced boundary of \(C_i=\{f_i=1\}\) the halfplane blow-up
gives \(P_hf_i\to1/2\). The Gaussian tail permits this limit from
local convergence of the blow-up. Gauss–Green and dominated
convergence give
\(\sum_i\int f_i\operatorname{div}(X P_hf_i)
\to\tfrac12\sum_i\int_{\partial^* C_i}X\cdot\nu_i=0\),
where the last equality uses \(\sum_i f_i=1\).
Thus the price term in (DC3) is zero for every \(X\). In
particular, \(\sum_i\beta_i f_i\) is constant on the connected
punctured plane in the distributional sense, so all prices of
labels present in \(f\) are equal.

For completeness, the first variation of the scaled Euclidean cut
\[
  E_h(f)=\frac{1}{2h}\sum_i\iint
              G_h(y-x)|f_i(y)-f_i(x)|\,dx\,dy
\]
is \(-2h^{-1}\sum_i\int f_i\operatorname{div}(X P_hf_i)\).
The derivative is relative to the compact deformation, so total
cut or area need not be finite. For fixed \(h\) the relative change
is integrable because one endpoint must lie in a bounded set.
For this variation, differentiating the two endpoints gives the
boundary expression, with the scalar volume term cancelling
after summing over the labels. Equivalently, pulling the flow back
to the original two endpoints and setting \(y=x+hz\) gives the
multiplicative bracket
\[
 \operatorname{div}X(x)+\operatorname{div}X(x+hz)
               -z\cdot\frac{X(x+hz)-X(x)}h.
\]
For each fixed \(z\), the measures
\(h^{-1}|f_i(x+hz)-f_i(x)|\,dx\) converge locally weakly to
\(|z\cdot Df_i|\). The signed quotients converge distributionally
to \(z\cdot Df_i\). Their variations are bounded above as measures
by an average of translates of \(|z\cdot Df_i|\), giving the matching
upper limit to lower semicontinuity. For \(h|z|\) below half the
distance of \(\operatorname{supp}X\) from zero, the bracket has size
\(O_X(1+|z|^2)\) and the quotient integral on the bracket support is
at most \(|z||Df_i|(K'')\) for a fixed compact \(K''\) off zero.
The rest of the \(z\) integral tends to zero by the Gaussian tail,
using \(|f_i(x+hz)-f_i(x)|\le1\) and that one endpoint must lie in
the support of \(X\). For a standard planar Gaussian \(Z\) and unit
normal \(n\),
\[
 \mathbb E\big[|Z\cdot n|(2\operatorname{div}X-Z^{\mathsf T}DXZ)\big]
 =\sqrt{2/\pi}\,(\operatorname{div}X-n^{\mathsf T}DXn).
\]
Since (DC3) implies the cut derivatives tend to zero along \(h_n\),
this yields Euclidean perimeter stationarity on the punctured plane,
\[
  \sum_i\int_{\partial^* C_i}\operatorname{div}_{T_i}X\,d\mathcal H^1=0 ,
  \tag{DC4}
\]
where \(T_i\) is the tangent line.

## Dilation rigidity

Let \(\mu=\sum_i |Df_i|\), and let \(b(x)\) be the squared
projection of the radial unit vector onto the tangent. The two
opposing normals at a reduced interface share the same tangent.
Apply (DC4) to \(X(x)=\chi(\log|x|)x/|x|\) to get
\[
 \int \bigl[\chi(\log|x|)(1-b(x))+\chi'(\log|x|)b(x)\bigr]\,
                    \frac{d\mu(x)}{|x|}=0.
\]
Both \(d\mu(x)/|x|\) and \(b(x)\) are invariant under multiplication
by \(r\). Choose \(\chi\ge0\) equal to one on \(N\) whole log periods,
tapering to zero at both ends over fixed widths with bounded
derivative. The derivative term is bounded independently of \(N\)
by local finite perimeter and scale invariance. The nonnegative
first term dominates \(N\) times the radial defect on one period.
Thus \(b=1\) almost everywhere for \(\mu\), and \(x\cdot Df_i=0\).
In log-polar coordinates this says that \(f_i\) has zero radial
derivative as a distribution. Hence \(f\) is conical. Its ordinary
angular partition is one-dimensional BV by finite perimeter on
one annulus and thus has finitely many jumps.

## Exact tails and the angular word

In the exact agreement case, every label occurs in the resulting
cone since every label of an actual maximizer is unbounded.
All prices are then equal. At each exterior ray with incident
labels \(i,j\), the unadjusted pair score vanishes by continuity and
the winner rule. Real analyticity extends this equality to the
entire supporting line.

In longitudinal and transverse coordinates \((s,v)\) about that line,
injectivity of the longitudinal Gaussian convolution gives
\[
 \int (1_{A_i}-1_{A_j})(s,v)e^{-v^2/(2\sigma^2)}\,dv=0
 \quad\text{for a.e. }s .
\]
For \(|s|\) outside the exceptional disk use \(A=C\), set \(v=|s|u\),
and use conicality. For each sign of \(s\) this gives a Laplace
transform in \(u^2\) vanishing on a half-line of positive transform
parameters. By analyticity and Laplace injectivity, the even part
of the contrast of \(C\) is zero. This argument can first damp
the density by an exponential to apply uniqueness for finite
measures. The contrast takes a distinct value on each of the
three labels, so reflection in the supporting line exchanges
\(i,j\) and preserves the third label.
[Longitudinal projection and Laplace injectivity, CX1](THREE_CELL_TWO_END_CONICAL_EXTERIOR.md#the-line-equations-give-two-reflections-of-the-cone)

Reflection at each ray preserves the angular boundary set, so the
gaps to the two neighboring rays are equal at every ray. All
gaps are therefore equal. Index the sectors cyclically with label
\(\ell_j\) between rays \(j\) and \(j+1\). Reflection at ray \(j\)
sends sector \(j-2\) to \(j+1\) and acts on labels by transposing
\(\ell_{j-1}\) and \(\ell_j\). Hence if the last three labels are
all distinct the next repeats \(\ell_{j-2}\), and if the last three
alternate between two labels the alternation continues. All
three labels occur, so the word repeats a three-cycle.

On a sufficiently large enclosing circle, at each point one
label is absent from a ball of radius a fixed positive fraction
of the circle radius. This is uniform because the exterior has
finitely many separated rays. The unit-width mass of that
label is Gaussian-small. Thus (SD1) gives adjusted-score degree
one in the centroid orientation. To compute the absolute
degree directly, take disjoint small angular intervals about the
rays. On each, the third raw score is uniformly below \(1/3\).
Away from those intervals, the pure-phase raw score is uniformly
above \(1/3\). Compare the raw score curve to the curve which
equals the relevant label vertex on each pure arc and interpolates
linearly between incident vertices on each ray interval. Their
straight homotopy avoids the barycenter. On each ray interval
both curves have the spectator coordinate below \(1/3\), and
on each pure arc both have the same coordinate above \(1/3\).
The centered prices are zero, so this is also the degree of the
adjusted score curve. Each repetition of the same three-cycle
traverses the probability triangle once in the same orientation.
Degree one forces a single three-cycle. Equal gaps now give the
regular simplex exterior.
[Unboundedness of every maximizing label](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md)
· [Adjusted-score degree, SD1](THREE_CELL_SCORE_DEGREE_AND_JUNCTION_ORIENTATION.md#transfer-on-a-curve-and-a-necessary-obstruction-at-infinity)

## What convergence alone supplies

The ordinary outward limit gives local convergence of the
rescaled indicators and convergence of the distance functions.
A local perimeter bound for the limit and the rate (DC1) remain
open. In physical coordinates, (DC1) is an \(o(1)\) total area
error on each expanding fundamental annulus. It gives uniform
score approximation at infinity by the finite angular cone
and transfers the degree computation. Exact pair traces,
which imply equality of angular gaps, need a separate argument
when agreement is only asymptotic. Indeed, any finite angular cone
with unequal gaps has exponentially small own-pair score on compact
subsegments of its rays away from the origin. On a fixed neighborhood
of each such subsegment the contrast is a centered binary halfplane
contrast, with zero convolution on the line. The error from the
rest of the cone is \(O(e^{-c/h^2})\) at bandwidth \(h\) by the
Gaussian tail. Thus even arbitrarily strong algebraic trace tolerances
alone leave unequal angular gaps possible. The exact-tail theorem also
leaves the compact discrepancy inside the cone unresolved.
[Ordinary outward convergence, PE7–PE9](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#geometric-convergence-of-the-essential-interfaces)
