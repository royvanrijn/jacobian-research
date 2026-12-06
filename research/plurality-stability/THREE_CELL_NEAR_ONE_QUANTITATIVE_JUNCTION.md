# Explicit local junction and comparison constants

The compact change comparison around the Euclidean tripod
has a quadratic deficit with an explicit constant. It gives
a quantitative noise-scale comparison when an exterior
tripod can be pinned, and an explicit conditional Gaussian
cutoff for defects of bounded noise-scale support. Pairwise
transversality and rank-two transversality have different
local requirements.

## A rank-one triple tie passes the small-ball test

Let \(b=1/8\) and choose \(a\) by
\(\Phi(a)-\Phi(b)=1/6\). In Euclidean coordinates \((x,y)\),
take \(A_3=\{0<x<b\}\cup\{x>a\}\), \(A_1\) its reflection
across \(x=0\), and \(A_2\) the complement. The sets are
cylindrical in \(y\). With \(P_i=G*1_{A_i}\), one has
\(P_i(0)=1/3\) and the gradients are \(0,\pm g\,\mathbf e_x\),
where
\[
   g=\phi(0)-\phi(b)+\phi(a)>33/100 .
\]
Indeed \(a<3/5\), and \(\phi(3/5)>33/100\).
Every pair contrast has Hessian norm at most
\(4\phi(1)<1\), by differentiating the Gaussian kernel
against its input bounded in \([-1,1]\). Thus for
\(|x|\le1/8\) the assigned extreme label is the winner
and beats either other label by at least \(|x|/5\).
The label \(A_2\) is absent inside the ball but ties at
its center. The score Jacobian has rank one.

In fact the partition strictly minimizes the relative
Gaussian cut against every nonzero change in
\(B_{1/8}\) with the exterior fixed. If the changed area
is \(m\), the region in this ball with \(|x|\le t\)
has area at most \(4(1/8)t\). Integrating the layer
bound gives \(2L\ge(2/5)m^2\) for the score regret.
For the self-interaction \(Q\), the three squared
\(L^1\) norms of the indicator changes sum to at most
\(2m^2\). Hence \(Q\le m^2/\pi\) and \(2L-Q>0\).
The example concerns a triple score tie on a specified
window. It makes no claim about compact changes on
larger windows or about rank-one genuine three-arm
junctions. In particular a small-ball test certifying
all pair gradients cannot certify rank two on its own.

### A genuine rank-one junction can minimize on a fixed local window

A genuine cusp example also follows from the same
one-direction gradient estimate. Fix \(s=1/100\).
Outside \(B_s\) prescribe label two on \(\{|y|\ge c\}\)
and split the remaining strip into labels one and three
according to the sign of \(x\), for \(9/10\le c\le21/20\).
Inside \(B_s\) let \(U_c\) minimize the unit Gaussian cut
with this exterior. There is a parameter \(c\) for which
the origin is a genuine triple junction of \(U_c\), all
three pair gradients are distinct, and the score
Jacobian has rank one.

For existence, maximize relative agreement first over
simplex-valued profiles on the ball. The kernel is
continuous on the ball square and the exterior score
is a bounded linear term. Weak-star compactness
gives a maximizer. A profile with two positive
components on a set of positive area admits a
two-sided transfer there. The strictly positive
Gaussian Fourier multiplier makes the average
interaction of the two signs strictly positive, so
the maximizer is ordinary. Such a maximizer assigns
a winning score almost everywhere.

Every candidate with this exterior has each of the
three ordered pair derivatives in the \(x\) direction
at least \(1/5\) throughout \(B_s\), ordering the
labels from left to right. At the center of the
unmodified horizontal-strip model the two adjacent
pair derivatives equal
\(\phi(0)(1-2\overline\Phi(c))>6/25\).
Moving within the ball changes a contrast derivative
by at most \(s\) since its Hessian has norm below one.
Changing the labels on the ball alters it by at most
\(2|B_s|\|\partial_x G\|_\infty\le s^2\).
Consequently the sublevel set \(\{|P_i-P_j|\le t\}\)
has area at most \(4st/(1/5)\) in the ball for each
pair, by slicing in \(x\). For any transfer from a
winning label, sum over the three unordered pairs
and integrate the resulting linear sublevel bound.
This gives \(2L\ge m^2/(60s)\), where \(m\)
is the changed area. Since \(Q\le m^2/\pi\),
the local minimizer is unique.

Changing \(c\) changes the exterior scores uniformly
on \(B_s\), since the moving exterior stripes have
Gaussian mass there tending to zero. Compactness
and uniqueness give weak-star continuity of \(U_c\)
on the ball and hence continuity of its central
scores. Its reflection symmetries follow from
uniqueness: reflecting \(x\) swaps labels one and
three, and reflecting \(y\) fixes all three. At the
two ends of the parameter interval the central label
two score lies on opposite sides of \(1/3\), since
it is within \(s^2/2\) of \(2\overline\Phi(c)\).
Thus there is a triple score tie for some \(c\).
At that parameter all \(y\) derivatives vanish,
and the pair gradients are distinct by the uniform
\(x\)-derivative bound. The second \(y\) derivative
of the label two score minus either extreme score
is positive. It is within \(s^2\) of
\(3c\phi(c)>1/2\), the value for the unmodified model.
Therefore label two wins strictly at \((0,y)\)
for all sufficiently small nonzero \(y\).
At \((x,0)\) the two extreme labels win on
opposite sides of zero. This proves that the
rank-one tie is genuine. The fixed exterior is part
of the example, and the minimization is on \(B_s\).

## Explicit tripod coercivity with a fixed exterior

Let \(Y\) denote the Euclidean regular tripod, and
let \(B\) be an ordinary partition equal to \(Y\)
outside a disk of radius \(R\ge1\) centered at the
vertex. Write \(m=|\{B\ne Y\}|\) and \(\mathcal J\)
for the relative cut in (P5). Then
\[
 \mathcal J(B)\ \ge\ \kappa_R m^2,\qquad
 \kappa_R=\frac{\exp(-6R^2)}{6400\pi R^2}.                  \tag{QJ1}
\]
The bound quantifies the three nonnegative costs in the
existing Euclidean fiber proof. Use coordinates \((s,x)\)
where \(s>0,x=0\) is the ray between \(A\) and \(B\),
and call their third label \(M\). Use the fiber
thresholds \(a_s,b_s\), width \(m_s=b_s-a_s\),
center \(c_s=(a_s+b_s)/2\), and centered rearrangement
\(U^*\) of (J11)--(J13).
[Euclidean fiber comparison](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement)

Let \(\delta_A(s),\delta_B(s)\) be the \(L^1(dx)\)
deviations of the two outer labels from their halfline
fibers at the mass-matching thresholds \(a_s,b_s\).
On a fiber at \(s\in[-R,R]\), changes occur in
\([-w_s,w_s]\) with \(w_s=\sqrt{R^2-s^2}\).
A mass-matching threshold lies between the smaller of the original
threshold and \(-w_s\), and the larger of that threshold and \(w_s\).
Indeed the corresponding lower and upper halfline indicators bound
the changed fiber pointwise, with the order reversed for a right
halfline. The original thresholds have magnitude \(\sqrt3(-s)_+\).
Thus \(|a_s|,|b_s|\le\sqrt3 R\), and \(\delta_A,\delta_B\le4w_s\)
by the triangle inequality and mass matching.

For comparison use unchanged fibers \(t\in[R,R+1/10]\),
where both thresholds are zero. At the normal translation that aligns
the two mass-matching thresholds, the excess in (J12) is precisely
\(\delta_A(s)\), respectively \(\delta_B(s)\).
The excess is \(2\)-Lipschitz in the translation.
It is at least half the deviation when the translation varies
by at most one quarter of the deviation. The magnitude of every
such translation is at most \((1+\sqrt3)R\).
On both intervals the product of the normal and tangential
densities is bounded below by
\[
  k_R=\frac{1}{2\pi}\exp(-6R^2),
  \qquad (1+\sqrt3)^2+(21/10)^2<12.
\]
Keeping one order of the pairs and the factor \(1/2\) for the
sum of binary disagreements, the contribution of (J12) is at least
\[
 \frac{k_R}{80}\int_{-R}^R(\delta_A^2+\delta_B^2)\,ds .
\]
For the same comparison fibers, (J13) is
\(F(m_s/2-c_s)+F(m_s/2+c_s)-2F(m_s/2)\).
Since \(F''=2\phi\), this is at least \(2\phi(\sqrt3 R)c_s^2\).
The resulting contribution is at least
\((k_R/10)\int_{-R}^R c_s^2\,ds\).

For the centered rearrangement, restrict to \(D=\{x>0\}\)
and write \(g(s,x)=-s-x/\sqrt3\). The reference third
indicator on \(D\) is \(1_{\{g>0\}}\). Let \(E\) be the
third-label discrepancy on \(D\) and \(m_+=|E|\).
By the calibration in (J10) its cost is at least the
nonnegative slack for its binary indicator against
\(\operatorname{sgn}(g(p)-g(q))\), integrated with kernel
\(2G(p-q)+G(p-\sigma q)\). Here \(\sigma q\) is reflection
in the pair line. For \(p\in E\) take \(q\) in the unchanged
strip \(-R-1/10\le s_q\le-R\), with \(g(q)\) strictly between
\(g(p)\) and zero and \(|g(q)|\le 1/10\). The slack is two.
The allowed \(q\) have area \((\sqrt3/10)\min(1/10,|g(p)|)\).
Both normal coordinates are in \([0,(6/5)\sqrt3 R]\)
and \(|s_p-s_q|\le(21/10)R\), so the kernel is at least \(k_R\).
The set \(E\) lies in a rectangle of area \(2\sqrt3R^2\),
and the portion of the rectangle where \(|g|<t\) has area
at most \(4\sqrt3Rt\). With \(t=\min(1/10,m_+/(8\sqrt3 R))\),
this yields
\[
 \int_E\min(|g|,1/10)\,dp
 \ge \frac{m_+ t}{2}\ge\frac{m_+^2}{40\sqrt3 R^2}.
\]
Thus the scalar calibration contributes at least
\(k_R m_+^2/(200R^2)\).

The total label defect is at most
\(\int_{-R}^R(\delta_A+\delta_B+2|c_s|)\,ds+2m_+\).
Indeed, compare successively with the halfline fibers
at \(a_s,b_s\), with their centered version, and with \(Y\).
Cauchy--Schwarz bounds the square of this sum by
\(8R\int(\delta_A^2+\delta_B^2)+32R\int c_s^2+16m_+^2\).
The three contributions dominate \(k_R m^2/(3200 R^2)\),
which proves (QJ1).
[Calibration criterion](https://arxiv.org/pdf/1905.00623)
[One-dimensional rearrangement, through the Riesz inequality](https://arxiv.org/pdf/math/0506336)

## Polynomial coercivity by neighboring fibers

For every ordinary \(B=Y\) off the centered disk \(B_R\), \(R\ge1\),
the same mismatch area \(m\) satisfies
\[
                         \mathcal J(B)\ \ge\ \frac{m^2}{8\,000\,000 R^3}.
                                                               \tag{QJ6}
\]
The three slacks from (J10)–(J13) can pay for one another along a
pair of neighboring fibers. This allows unrestricted measurable
threshold increments.

### The interval chain

Put \(\Psi(v)=|v|\min(|v|,1)\). Cover \([-R,R]\) by \(N=\lceil
8R\rceil\) consecutive intervals \(I_1,\ldots,I_N\) of length
\(\ell=1/4\) starting at \(-R\), and set \(I_0=[-R-\ell,-R]\).
Denote the union of ordered pairs \((s,t)\in I_j\times I_{j-1}\)
by \(\mathcal E\). These satisfy \(0\le s-t\le1/2\).
For a nonnegative function \(f\) supported in \([-R,R]\), let
\(d_f(s,t)=(f(s)-f(t))_+\) and \(E_f=\int_{\mathcal E}\Psi(d_f)\).
Independent uniform points in a chain of intervals give
\(f(s_j)\le\sum_{k\le j}d_f(s_k,s_{k-1})\), since \(f\) is
zero on \(I_0\). Squaring before integrating, Cauchy–Schwarz
gives
\[
 \int f^2 \le \frac{N(N+1)}{2\ell}
               \int_{\mathcal E} d_f^2 \le 180R^2 \int_{\mathcal E}d_f^2 .
\]
This also proves the pinned \(L^2\) estimate for signed functions
by applying it to their absolute values.

To keep the linear part of \(\Psi\), use \(v\le\sqrt{\Psi(v)}+\Psi(v)\)
for \(v\ge0\). Let \(J_f=\int f\). Averaging the same chain before
squaring gives each edge \(k\) weight \(N-k+1\). If its \(\Psi\)
integral is \(E_k\), its contribution to \(J_f\) is at most
\((N-k+1)(\sqrt{E_k}+E_k/\ell)\). Consequently
\[
 J_f\le \sqrt{285R^3 E_f}+36R E_f,
 \qquad
 J_f^2\le861R^3 E_f\quad\text{if }0\le f\le4R.                 \tag{QJ7}
\]
Indeed \(\sum_{k=1}^N k^2\le285R^3\), \(N/\ell\le36R\) and
\(J_f\le8R^2\). For \(J_f>0\), use
\(\sqrt{285R^3E_f}\le J_f/2+285R^3E_f/(2J_f)\).
These are one-dimensional finite-horizon Dirichlet estimates.
[Foss, Theorem 5.2](https://arxiv.org/abs/1911.10292)

### The third label pays for large width increments

Write \(q_s=m_s/2\) and use the score coordinate
\(g=-s-x/\sqrt3\) on the half-plane \(x>0\). At \(s\) it
ranges over \(g<U_s=-s\), and the centered third indicator
is \(1_{\{g>D_s\}}\), where \(D_s=U_s-q_s/\sqrt3\).
The reference threshold is \(\min(0,U_s)\). For \(t\le s\)
set
\[
 d=|D_s-\min(D_t,U_s)|,\qquad
 f(s)=|D_s-\min(0,U_s)|=\frac{|m_s-m_Y(s)|}{2\sqrt3}.
\]
Clipping both \(D_t\) and \(\min(0,U_t)\) at \(U_s\) is a
contraction, with the latter becoming \(\min(0,U_s)\). Thus
\[
 (f(s)-f(t))_+\le d,\qquad |q_s-q_t|\le\sqrt3(d+s-t).
                                                               \tag{QJ8}
\]
The second inequality uses
\(0\le D_t-\min(D_t,U_s)\le s-t\).

The two thresholds \(D_s,\min(D_t,U_s)\) enclose an interval
of length \(d\) in the common score-coordinate domain.
On this interval one fiber has third indicator one and the
other zero. Of pairs in the interval with score separation
at most \(1/2\), retain the orientation for which the fiber
with indicator one has the lower score. This triangle or
truncated triangle has area at least
\((d/2)\min(d,1/2)\). The pointwise scalar calibration slack
is two on these pairs. The Jacobian \(dx\,dy=3\,dg\,dg'\),
and the physical pair displacement has squared norm at most
\(13/4\) since
\(|x-y|\le\sqrt3(|s-t|+|g-g'|)\).
The kernel in (J10) is at least \(2k\) there, where
\(k=e^{-13/8}/(2\pi)>1/32\). Denote by \(W(s,t)\) the
contribution of this orientation of the fiber pair to
the scalar calibration. Then
\[
 W(s,t)\ge 6k d\min(d,1/2),\qquad
 \Psi((f(s)-f(t))_+)\le(3k)^{-1}W(s,t).                     \tag{QJ9}
\]
The clipping matters on the positive ray. For \(0<t<s\),
if \(q_s=0\) and \(0<q_t\le\sqrt3(s-t)\), then there are no
inversions between these two fibers. Every point of label
\(M\) on \(t\) has score at least \(U_s\). In this example
\(f(s)<f(t)\) and the two-sided width difference is nonzero.
The left-pinned chain requires only the increasing part.

### The sorting and centering slacks

For an ordered neighboring pair \((s,t)\), let \(S_A,S_B\)
be the two (J12) slacks integrated in the normal
displacement and multiplied by \(\phi(s-t)\).
Let \(C\) be the (J13) slack times \(\phi(s-t)\).
For these three quantities we use only one order,
accounting for the factor \(1/2\) in the ordinary cut
by symmetry. The scalar term \(W\) already uses one
order in (J10). In particular
\[
             \int_{\mathcal E}(S_A+S_B+C+W)\le\mathcal J(B).
                                                               \tag{QJ10}
\]

Put \(u=|c_s-c_t|\), \(v=|q_s-q_t|\). The centering
slack before multiplication by \(\phi(s-t)\) is
\(\int_{-u}^u(u-|z|)2\phi(v+z)\,dz\).
For \(v\le2\), symmetrize in \(z\) and use
\(\phi(v+z)+\phi(v-z)\ge2\phi(\sqrt{v^2+z^2})\).
Restrict to \(0\le z\le\min(u,1)\).
This gives \(C\ge\phi(1/2)\phi(\sqrt5)\Psi(u)\ge\Psi(u)/90\).
For \(v>2\), (QJ8)–(QJ9) give
\(W\ge3k(1/\sqrt3-1/4)v\ge v/34\).
This pays for \(\Psi(u)\) if \(u\le2v\).
If \(u>2v>4\), restrict the centering integral to
\(|v+z|\le1/2\), where \(u-|z|\ge3u/8\).
This gives \(C\ge (3/4)\phi(1/2)^2 u\).
Combining the cases yields
\[
                              \Psi(u)\le90(C+W).             \tag{QJ11}
\]
Under a uniform increment bound \(|a_s-a_t|,|b_s-b_t|\le L\)
on the edge, strong convexity also directly gives
\(C\ge2\phi(s-t)\phi(L)u^2\).

For label \(A\), put \(d_A=|\delta_A(s)-\delta_A(t)|\),
\(\alpha=|a_s-a_t|\), and take \(h_0=a_t-a_s\).
At that shift the reference halflines agree, so the triangle
inequality gives the lower bound \(d_A\) on the changed
fibers' disagreement. At other shifts, compare the two
fibers after subtracting their respective mass-matching
halflines. The reverse triangle inequality gives
disagreement at least \(d_A-|h-h_0|\). Subtracting the
lower bound in (J12) shows
\[
          \operatorname{Slack}_A(s,t,h)\ge d_A-2|h-h_0|.
\]
Integrating over \(|h-h_0|\le\min(d_A,1)/4\) yields
\[
 S_A\ge\tfrac14\phi(s-t)\phi(\alpha+1/4)\Psi(d_A).
\]
In particular \(S_A\ge\Psi(d_A)/400\) when \(\alpha\le2\).

For \(\alpha>2\), the two centering and width slacks
control \(\alpha\), since \(\alpha\le u+v\).
If \(v<3/2\), then \(u\ge\alpha/4\) and \(u\ge1/2\).
Use the symmetrized centering estimate with \(\sqrt{13}/2\)
in place of \(\sqrt5\), which gives \(C\ge\alpha/300\).
If \(v\ge3/2\) and \(\alpha\le2v\), then
\(d\ge(1/\sqrt3-1/3)v\) by (QJ8) and
\(\min(d,1/2)\ge9/25\). This gives \(W\ge v/62\ge\alpha/124\).
If \(\alpha>2v\), then (QJ11) controls \(u\ge\alpha/2>1\).
Thus \(\alpha\le300(C+W)\).
For \(d_A\le3\alpha\) this pays for \(\Psi(d_A)\).
For \(d_A>3\alpha>6\), use \(|h|\le1/4\) in the
sorting bound, giving slack at least \(d_A/4\) and
\(S_A\ge d_A/100\). The right halfline has the same proof.
In summary
\[
       \Psi(d_i)\le400 S_i+900(C+W),\qquad i=A,B.            \tag{QJ12}
\]
This step pays for large threshold shifts directly in
the joint energy. An assumption on their frequency or
an averaged increment bound is unnecessary.

### Combining the estimates

Use (QJ7) for \(\delta_A,\delta_B,|c|,f\), each bounded by
\(4R\) from compact support. Write
\(J_S=\int_{\mathcal E}(S_A+S_B)\) and
\(J_{CW}=\int_{\mathcal E}(C+W)\).
The mismatch bound in the fixed-exterior comparison gives
\(m\le J_{\delta_A}+J_{\delta_B}+2J_{|c|}+2\sqrt3 J_f\).
The two sorting energies sum to at most
\(400J_S+1800J_{CW}\). The other two energies are at most
\(90J_{CW}\) and \(11J_{CW}\).
Therefore
\[
 m\le \sqrt{861R^3}\left(\sqrt{800J_S}
               +(60+2\sqrt{90}+2\sqrt{33})\sqrt{J_{CW}}\right).
\]
Cauchy–Schwarz and (QJ10), using
\(861(800+91^2)<8\,000\,000\), prove (QJ6).

The same edge energy also controls central area more strongly.
For \(1\le M\le R\), only \(10M\) endpoint cells can intersect
\([-M,M]\). In the \(L^1\) chain, the weight of an edge is at
most \(10M\), so the sum of squared weights is at most
\(900 M^2 R\). The linear term has coefficient \(40M\) and
\(\int_{-M}^M f\le8MR\). The same Young inequality now gives
\((\int_{-M}^M f)^2\le1540 M^2R E_f\).
Apply this estimate to each of the four fiber functions.
The sum of their contributions on \([-M,M]\) bounds the
label discrepancy inside \(B_M\); hence
\[
           |\{B\ne Y\}\cap B_M|^2
                      \le14\,000\,000\,M^2R\,\mathcal J(B).
                                                               \tag{QJ13}
\]

The exponent three is sharp for a bound in terms of the
**total** changed area. For fixed small \(t>0\) use the
cutoff translation in (J4). Its defect is supported in
\(B_{3R}\) and its relative cut is \(O(t^2/R)\).
In \(B_{R/2}\) it is the literal translation of the tripod.
A vector transverse to one open ray changes a strip of
width proportional to \(t\) and length proportional to \(R\)
there, so \(m\) is at least a constant times \(tR\).
[Cutoff translation estimate (J4)](EUCLIDEAN_THREE_CELL_JUNCTION.md#a-fractional-obstruction-to-convex-total-variation-calibration)


## Relative score coercivity for arbitrary compact changes

For an ordinary Euclidean competitor \(B=Y\) off \(B_R\), \(R\ge1\),
let \(L_1(B)\) be the Euclidean score regret in (ET1). Then
\[
              \mathcal J(B)\ge \frac{L_1(B)}{1.2\cdot10^7 R^2}.
                                                               \tag{QJ17}
\]
No mass constraint or restriction on the transfer arrows is needed.

Indeed (RC3) bounds the linear regret \(L_{\rm lin}\) by
\(1.2\cdot10^7 R^2\mathcal J(B)\). In the reference simplex, the
difference of its two linear score vectors has unit length and
points normally into the first of the two cells. The linear
regret on an \(i\)-to-\(j\) transfer is therefore the distance
to their tie plane. The Euclidean convolved score contrast
\(G*(1_{Y_i}-1_{Y_j})\) vanishes on that plane by reflection
and has normal Lipschitz constant at most
\(\mathbb E|Z|=\sqrt{2/\pi}<1\), for scalar standard normal
\(Z\). The bound follows by differentiating the Gaussian
density, since the indicator contrast has absolute value at
most one. Integrating over the transfers gives
\(L_1(B)\le L_{\rm lin}\), proving (QJ17). The cutoff translations
in (J4) have regret of order \(R\) at fixed nonzero translation
and relative cut of order at most \(R^{-1}\), so the power two
in the relative comparison is sharp.

Equations (ET1)–(ET6) now transfer (QJ17) to all Gaussian defects
supported in a ball of physical radius at most \(c e^{1/3}\),
for an absolute \(c>0\) and all sufficiently small
\(e=\sqrt{2(1-\rho)}\). More precisely, for a centered physical
ball of radius \(eR\) with \(1\le R\le c e^{-2/3}\), the deficit
is at least \(c'R^{-2}\) times the exact Gaussian regret for an
absolute \(c'>0\). This comparison allows unrestricted topology
inside the ball. A localization or gluing argument is still
needed to apply it to a whole arbitrary maximizer.

[Quantitative linear-score comparison (RC3)](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md#squared-fiber-deviations-and-linear-score-regret)
· [Gaussian change-of-kernel estimate (ET1)–(ET6)](EUCLIDEAN_SIMPLEX_JUNCTION_TRANSFER.md#comparing-a-weighted-gaussian-cut-to-ordinary-euclidean-cuts)
· [Cutoff translations (J4)](EUCLIDEAN_THREE_CELL_JUNCTION.md#a-fractional-obstruction-to-convex-total-variation-calibration).

## Pinning a noise-scale model without enumeration

Let \(u\) be an ordinary Euclidean unit-kernel profile
whose cut gain under any change in \(B_R\) is at most
\(\varepsilon\), and let \(Y\) be a translated or rotated
tripod with apex at the center of that ball. Define
\[
  \tau_R=\iint_{x\in B_R,\ y\notin B_R}
                  G(y-x)\mathbf1_{\{u(y)\ne Y(y)\}}\,dx\,dy.
\]
Use the comparator which replaces \(u\) by \(Y\) on the
ball. Change its exterior and the exterior of \(u\) to
\(Y\) in the relative cut. The only added terms are
interactions across the ball boundary. The product of
the two label-difference vectors is bounded in absolute
value by two, and there are two orders. Thus (QJ1) gives
\[
  |\{u\ne Y\}\cap B_R|
       \le \sqrt{(\varepsilon+4\tau_R)/\kappa_R}.             \tag{QJ2}
\]
For a checked annulus of width \(L\) outside \(B_R\),
the exterior discrepancy is bounded by the changed
area in the annulus plus
\(\pi R^2\exp(-L^2/2)\). This is an analytical
replacement for an exhaustive microscopic model
test when a tripod exterior can be checked with that
accuracy. The small prefactor \(\kappa_R\) is a cost of
this particular exterior pinning argument.

A relative bound uses both defect sets in the exterior error.
Write \(m_{\rm in}=|\{u\ne Y\}\cap B_R|\) and let the width-\(L\)
annulus have mismatch area \(A_{\rm ann}\).
The exterior error in (QJ2) pairs only the changed interior with
the discrepant exterior. Its absolute value is at most
\(4b\,m_{\rm in}\), with \(b=A_{\rm ann}/(2\pi)+e^{-L^2/2}\).
Here the tail bound applies at each changed interior point.
Write \(\kappa=\max(\kappa_R,1/(8\,000\,000R^3))\).
For \(B=u\) inside \(B_R\) and \(Y\) outside it, the two
comparisons give
\[
 \kappa\,m_{\rm in}^2\le\mathcal J(B)\le\varepsilon+4b\,m_{\rm in},
 \qquad
 m_{\rm in}\le \frac{2b+\sqrt{4b^2+\kappa\varepsilon}}{\kappa}.
                                                               \tag{QJ14}
\]
In particular the response to annular mismatch is linear.
Using \(m_{\rm in}\le\sqrt{\mathcal J(B)/\kappa}\) in the upper
bound and applying (QJ13) yields, for \(1\le M\le R\),
\[
   |\{u\ne Y\}\cap B_M|
   \le \sqrt{14\,000\,000}\,M\sqrt R\,
                     \left(\sqrt\varepsilon+\frac{4b}{\sqrt\kappa}\right).
\]
The annular term in a fixed central window thus grows at most
quadratically in the comparison radius when using (QJ6).

For example take \(R=5\), \(L=9\).
Annular mismatch at most \(4\cdot10^{-13}\) and cut gain at most
\(10^{-16}\) imply \(m_{\rm in}\le1/2000\).
Indeed \(\kappa\ge10^{-9}\) and
\(\varepsilon+4b/2000<\kappa/2000^2\).
This replaces the exponentially small annular budget of the
distant-strip estimate. With larger windows, a mesoscopic
model test must still supply accuracy at the radius it returns.
For a fixed central radius, it suffices along a sequence
\(R\to\infty\) that \(R\varepsilon\) and \(R^2 A_{\rm ann}\)
tend to zero, with width \(L\ge\sqrt{6\log R}\).
Using (QJ16) for exact Gaussian maximizers, the gain condition
follows from \(R^5e(1+M)\to0\), where \(M\) here denotes the
bounded physical location of the window. Qualitative model
convergence leaves the needed annular accuracy at the returned
radius unevaluated.

### Gaussian compact replacements with polynomial radius cost

Let \(A\) be an actual balanced planar Gaussian maximizer
with coarse label distance at most \(10^{-8}\) from a
simplex. Rescale at \(x_0\in B_M\) by \(e\) and let
\(\delta=e(1+M)\), \(R\ge1\). If \(\delta R^2\le10^{-12}\),
its Euclidean cut gain under any ordinary replacement in
\(B_R\) is at most
\[
                      6\cdot10^{12}R^2 e+140R^4\delta.
                                                               \tag{QJ16}
\]
To see this use the two separated volume corrections from
the pairwise argument. Their supports can be chosen disjoint
from the changed ball of physical radius \(Re\le10^{-12}\).
The mass error in the label plane is at most
\(9R^2 e^2\phi_a(x_0)\), since the ratio of the Gaussian
marginal to \(\phi_a(x_0)\) on that ball is at most
\(\exp(e^2M^2/(8a^2)+eMR)<2\).
The parameter norm is at most \(4\cdot10^5\) times the
mass error, inside the stated small parameter box.
Apply the derivative bound for these remote flows to the
partition after the replacement. Its widened noise is at
most \(4e+R^2e^2\) by the two-marginal estimate and the
global Gaussian density bound. Thus the cut derivative
bound \(10^6e\) in each flow direction still holds.
The repair cost divided by \(e^2\phi_a(x_0)\) is at most
\(6\cdot10^{12}R^2 e\).

In the rescaled uncorrected comparison the midpoint density
ratio has error at most
\(\delta(2|q|+|q|^2)\exp(2\delta |q|)\) for midpoint
coordinate \(q\), as in the radius-\(1/8\) calculation.
If a pair meets \(B_R\) and its displacement has norm \(t\),
then \(|q|\le R+t/2\). The error is at most
\(R^2\delta (3+2t+t^2/4)\exp(.02+.01t)\).
Its expected factor multiplying \(R^2\delta\) is below 20
for a standard planar Gaussian displacement. For example
use \(2t\le1+t^2\) in the polynomial and exponent and
integrate the zero and second moments of the resulting
Gaussian. Integrating over the two orders and the ball
area gives the second term in (QJ16). The corrected
competitor is balanced, which proves the gain bound.
The radius-five pinning example has \(\varepsilon\le10^{-16}\)
whenever \(\delta\le6\cdot10^{-31}\). It still requires the
annular mismatch assumption.
[Remote Gaussian volume corrections](THREE_CELL_NEAR_ONE_QUANTITATIVE_TRANSVERSALITY.md#explicit-transfer-to-bounded-gaussian-noise-windows)

[Changed-area and volume-neutral comparisons](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md)
give linear gain bounds in the actual mismatch area. They also give
a nondegenerate triple tie under a compatible fitted model.

## A quantitative rank-two check for a fitted tripod

For the unweighted Euclidean scores at the vertex of a
regular tripod, the label gradients are
\(\sqrt3/(2\sqrt{2\pi})\) times the unit bisectors.
The Jacobian with rows \(\nabla(P_1^Y-P_2^Y)\) and
\(\nabla(P_2^Y-P_3^Y)\) has smallest singular value
\(3/(4\sqrt\pi)\). Suppose that at a triple tie of
the candidate, its adjusted scores differ componentwise
from the tripod scores by at most \(10^{-4}\), and
the two gradient contrasts differ by at most \(10^{-2}\)
each in Euclidean norm. Then the candidate Jacobian has
smallest singular value greater than \(1/3\).

In fact at the tie the spread of the tripod scores is
at most \(2\cdot10^{-4}\). In a tripod sector at distance
\(l\) from its apex, one of the two pair lines has inward
distance at least \(\sqrt3l/2\). The Euclidean margin in
(P5), with \(c_*>1/200\), then places the tie within
\(1/20\) of the apex. The contrast Hessians have norm
less than one. The Jacobian loses at most
\(\sqrt2/20+\sqrt2/100\) in operator norm relative to
the vertex Jacobian, proving the bound. This is a
two-row singular-value test.

For example, at a triple tie of unit Gaussian Euclidean
scores adjusted by prices of absolute value at most
\(10^{-5}\), it is sufficient that the label mismatch
with some tripod in the radius-five ball about the tie
be at most \(1/2000\). Each unadjusted score error is
at most \(m/(2\pi)+\exp(-25/2)\), and its gradient
error is at most \(m/(2\pi)+6\exp(-25/2)\).
These follow by splitting the convolution at radius five
and applying the two-dimensional Gaussian radial
moments. Together with the price error they meet the
preceding cutoffs. The tripod need not initially be
centered at the tie, and its rotation is arbitrary.
The needed mismatch can come from (QJ2) if an annulus
can be pinned. In noise coordinates for the Gaussian
maximizers, the conditional mean and variance errors
from (MR1) must fit inside the same score and gradient
tolerances.
[Approximate minimality for Gaussian maximizers](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md#transfer-to-actual-gaussian-maximizers)

## Direct transversality at a fitted halfplane

Suppose adjusted scores in noise coordinates differ at a
point by at most \(10^{-4}\) per label from the scores of a
Euclidean binary halfplane, and the contrast gradient differs
by at most \(10^{-2}\) in norm. The model scores are
\(\Phi(t),1-\Phi(t),0\), where \(t\) is signed distance to the
line. The spectator cannot be a winner since the maximum model
score is at least \(1/2\). If the two present labels tie, then
\(|\Phi(t)-1/2|\le10^{-4}\), which gives \(|t|<1/1000\) by
integrating \(\phi\). Their adjusted difference has gradient
norm at least \(2\phi(1/1000)-10^{-2}>3/4\) and their score
gap over the spectator exceeds \(49/100\).
The same score and gradient estimates from a radius-five
mismatch bound in the tripod test apply to this binary template.
A constant template with the same score accuracy has a
unique winner. These tests give the needed transversality
directly wherever there is an appropriate fitted model.
For a fitted tripod at its triple tie, the singular-value
estimate gives each pair gradient a lower bound of \(1/3\).
For actual Gaussian scores the transfer to these fitted
tests is explicit. At \(x_0\in B_M\) rescale around \(x_0\)
by the noise length \(e\). At the resulting origin the
conditional kernel has center \(-e x_0/2\) and standard
deviation \(a=\sqrt{(1+r)/2}\). Its center has derivative
\(rI\) with respect to the rescaled input. For \(r\ge3/4\)
one has \(1-a\le e^2/7\). The unit-direction derivatives
of the density \(G_a\) satisfy
\[
 \|\partial_v G_a\|_1<1,\quad
 \|\partial_v\partial_w G_a\|_1<3,\quad
 \|\partial_a G_a\|_1<5,\quad
 \|\partial_a\partial_v G_a\|_1<8 .
\]
Indeed the respective bounds from the Gaussian derivative
formulas are \(\sqrt{2/\pi}/a\), \(2/a^2\), \(4/a\),
and \(7\sqrt{2/\pi}/a^2\).
Consequently the score and scaled-gradient differences
from convolution at unit variance and zero translation
are at most \(eM/2+5e^2/7\) and
\(3eM/2+(8/7+1/2)e^2\), respectively.
If \(e(1+M)\le10^{-6}\), the centered prices have magnitude
at most \(10^{-5}\), and the area fit within the radius-five
noise window is at most \(1/2000\), these additional
errors fit inside the stated score and contrast tolerances.
This applies at a halfplane tie or a tripod triple tie,
with poses chosen in each window.

## Explicit radii from local transversality

In Gaussian noise coordinates the norm of every
pair-contrast Hessian is below two. In fact the bound
\(4\phi(1)\) for the unit Gaussian must be multiplied
by \((er/\sigma)^2\le1\). Each individual score
has noise-coordinate gradient norm below one.
At a strictly binary tie, let \(\Delta>0\) be the
adjusted spectator gap and let \(\gamma>0\) be a lower
bound on the scaled pair gradient. With tangent
coordinate \(s\) and normal coordinate \(t\), put
\[
 b_{\rm line}=\min(\Delta/8,\gamma/16).
\]
On the square \(|s|,|t|\le b_{\rm line}\) the
spectator stays below the competing pair, and the
pair difference has positive normal derivative
at least \(\gamma/2\). At \(t=0\) the value of the
difference has magnitude at most \(s^2\), by the
Hessian bound and its zero tangential derivative at
the tie. The values at \(t=\pm b_{\rm line}\) have
opposite signs. The active tie is therefore a
unique normal graph with
\[
 |t(s)|\le 2s^2/\gamma,\qquad
 |t'(s)|\le 8|s|/\gamma .
\]
This is a local chart aligned to its own tie normal.

At a triple tie satisfying the fitted-tripod rank-two
test, take the two score differences as coordinates.
Their derivative at the tie has inverse norm
at most three. On the noise ball of radius \(1/100\)
the norm of the derivative change is at most
\(2\sqrt2/100\). The fixed-Jacobian inverse map
is a contraction of that ball into itself for
targets of norm at most \(1/400\).
Consequently the score-coordinate chart is injective
on the source ball and covers the target ball.
The winner regions within those score coordinates
give the three incident interfaces.

For example, the explicit pairwise estimate gives
\(\gamma=9\cdot10^{-10}\) on \(B_{3000}\) if
\(r\ge1-5\cdot10^{-74}\) and the coarse label
distance is at most \(10^{-8}\).
The pairwise noise tolerance comes from the
recoloring gain and mass-repair constants, with a
polynomial dependence on the physical radius after
canceling the local Gaussian density. The fitted
rank-two condition, coarse distance assumption and
synchronization of these local charts are separate
inputs. The cutoff here certifies the pairwise chart
conditionally, while (QJ3) certifies an exact
comparison on its bounded-support class.
[Quantitative pairwise transversality](THREE_CELL_NEAR_ONE_QUANTITATIVE_TRANSVERSALITY.md)
[Multiscale alignment](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md#dyadic-flux-comparison)

## An explicit Gaussian cutoff for bounded noise-scale defects

Let \(e=\sqrt{2(1-r)}\) and \(R\ge1\). If a planar
ordinary partition \(A\) agrees with the central simplex
outside \(B_{Re}\), then
\[
 e^2\le\frac{\exp(-6R^2)}{80\,000\,000\,R^5}
 \quad\Longrightarrow\quad
 S_r(T)-S_r(A)
 \ge \frac{\kappa_R}{8\pi}\,
             \frac{|\{A\ne T\}|^2}{e^2}.                  \tag{QJ3}
\]
Balance is unnecessary. In particular
\(r\ge1-1.5\cdot10^{-11}\) suffices for radius \(R=1\)
in noise units. To prove the bound, divide the
deficit by \(e^2\) in noise coordinates as in (P9).
Its weight is \(G(y-x)\phi_a(e(x+y)/2)\),
with \(a^2=1-e^2/4\). Put \(c_0=1/(2\pi)\).
For \(|x|\le R\) and \(y=x+z\), with \(e\le1/2\),
\[
 \begin{split}
 \big|\phi_a(e(x+y)/2)-c_0\big|
   &\le c_0e^2(1+2R^2+|z|^2),\\
 \big|\nabla_x\phi_a(e(x+y)/2)\big|
   &\le c_0e^2(2R+|z|).
 \end{split}
\]
The derivative is at fixed \(y\). Using
\(\mathbb E|Z|<2\), \(\mathbb E|Z|^3<4\),
the error in a pair score gradient relative to
the Euclidean score multiplied by \(c_0\) is
bounded by \(14c_0e^2R^2\). The error vanishes
on the pair line by reflection, so the resulting
regret satisfies
\(|L_e-c_0 L_0|\le2800c_0e^2R^3L_0\).
This uses the margin \(c_*\min(t,1)\ge t/(200R)\)
at inward normal distance \(t\le R\).

On \(B_R^2\) directly use \(|x+y|\le2R\) to bound the
self-interaction error by \(6c_0^2 e^2 R^2m^2\),
where \(m=|\{A(e\,\cdot)\ne Y\}|\). Indeed the
sum of the squared indicator-change \(L^1\) norms
is at most \(2m^2\). With \(Q_0\le2c_0 m^2\)
and \(2L_0=\mathcal J+Q_0\),
\[
  2L_e-Q_e
  \ge (c_0-2800c_0e^2R^3)\mathcal J
        -5606c_0^2e^2R^3m^2 .
\]
The displayed cutoff makes the coefficient of \(\mathcal J\)
at least \(c_0/2\) and the error at most
\(c_0\kappa_R m^2/4\). Apply (QJ1) and return to
physical coordinates. This quantifies (P9) for its
bounded-support class.

Using (QJ6) in the same comparison gives a polynomial noise
condition. If
\[
                    e^2\le\frac{1}{30\,000\,000\,000 R^6},
                                                               \tag{QJ15}
\]
then the lower bound in (QJ3) holds with
\(1/(8\,000\,000 R^3)\) in place of \(\kappa_R\).
Indeed \(2800 e^2 R^3\le1/2\) and
\(22424c_0\cdot8\,000\,000<30\,000\,000\,000\).
For \(R=5\), \(\rho\ge1-10^{-15}\) suffices for a
defect supported inside the centered radius-\(5e\) ball.
For \(R=1\), the criterion in (QJ3) remains stronger.

## Explicit core coercivity and the quadratic cutoff term

Let \(f\) be the clipped inner speed used in (R6),
orthogonal to the rotation, and \(b\) its standard
constant projection. Use the energy \(E(f)\) from
(R4), the sum of the standard and sign squared
differences with their \(1/2\) normalization. For
\(r\ge3/4\),
\[
 \mathfrak q_r(f)
  \ \ge\ \frac{E(f)+e\|f\|_\nu^2}{32}
                    -19e\|b\|_\nu^2 .                     \tag{QJ4}
\]
The row identity (S17) writes the form as \(E/r\)
minus a potential on the standard component. Its
pointwise coefficient is \((1-r)a_r/r^2\le3e/4\),
since (S15) bounds \(a_r/r\le 5\phi(0)/(2\sigma)<1/\sigma\).
For \(f-b\) the gap (S37) is at least \(4e/25\)
on its squared norm. Take \(1/10\) of the row
identity bound and \(9/10\) of the gap to get
\((E+e\|f-b\|_\nu^2)/16\).
Restoring \(b\) changes no squared-difference term.
Its potential cross term and square cost at most
\(e\|f-b\|_\nu^2/32+(75/4)e\|b\|_\nu^2\).
Use the orthogonality of the projection to obtain (QJ4).
[Interface gap and row identities](SIMPLEX_INTERFACE_SYMMETRY.md)
[Core comparison (R6)](THREE_CELL_NEAR_ONE_EXACT.md#cutoff-rotation-gauge-and-balance)

The pure quadratic cutoff contribution in (R12)
admits the bound \(15(E_C+E_O)/R^2\).
Choose \(\chi=\cos\vartheta,\psi=\sin\vartheta\)
with \(|\vartheta'|\le2/R\) on the transition.
For \(s\in[R/2,6R]\) and \(eR\le1/3\),
\(\mathbb E[(S'-s)^2\mid S=s]\le 2e^2\).
The normal pair density at the origin is below \(1/(5e)\).
The squared difference of the two cutoff coefficients
is bounded by \(4(s-t)^2/R^2\).
With \(2|g(s)g(t)|\le g(s)^2+g(t)^2\),
this gives \(8e/(5R^2)\) times the sum of graph
squared norms on the annulus. If the shifted
tangential Gaussian weights are within a factor two
and each clipped height has magnitude at most \(1/2\),
then the inner and outer terms in (R13) satisfy
\(e\sum_k\int g_k^2d\gamma_1\le 6E_C+9E_O\).
For the inner term use \(2/\phi(0)<6\).
For the outer term use
\(|\Phi(u)-1/2|\ge |u|/3\) on that height interval.
This proves the stated coefficient for the quadratic
term. The relative density and separated-pair
remainders of (R12) still require their own bounds.
[Annular comparison (R12)](THREE_CELL_NEAR_ONE_EXACT.md#localizing-the-comparison-in-the-graph-annulus)

## Explicit exterior coercivity

For \(R\ge500\), \(eR\le1/3\), and tube aperture
at most \(1/16\), the exterior estimate in (R7) holds
with
\[
                     N_r(O)-N_r(T)\ge E_O/256.            \tag{QJ5}
\]
Here \(E_O\) has exactly the terms specified in (R7),
including both binary merges and the regret reserve
\(e^2R^2 L_O\). We give constants in the exterior proof.
[Definition of the exterior energy](THREE_CELL_NEAR_ONE_EXACT.md#the-clipped-competitors-and-their-energies)
[Tube comparisons (CT1)--(CT10)](THREE_CELL_EXTERIOR_TUBES.md)

**Binary coercivity.** In (CT1) one can take \(c=1/25\).
On an interval of length at most \(\sigma\), the
Mehler density relative to the product marginals is
at least \(\exp(-1/2)/\sigma\).
For a longer interval keep its more massive
one-sided part, of mass at least \(d/2\),
and reflect if necessary. If this subinterval is short,
apply the previous bound. If it is long with left
endpoint \(a\) satisfying \(a\sigma\ge1\), the initial
block of length \(\sigma\) retains a fraction at least
\(1-\exp(-1)\) of its mass and has the same density bound.
Otherwise restrict the first endpoint to the first
two units, retaining a fraction at least \(1-\exp(-2)\).
For such an endpoint \(x\),
\(0\le (1-r)x/\sigma\le 6/5\) using \(e\le1/2\).
The interval contains a segment of length \(\sigma\)
within distance \(\sigma\) of \(x\). Its conditional
probability is at least \(\Phi(11/5)-\Phi(6/5)\).
Each case gives the claimed constant.

The negative diagonal cost in (CT2) is at most
\((3/2)e\,p(s)^2\). For \(u\ge0\), use the exact
derivative in (R12) to bound its absolute value by
\(4\phi(0)(1-r)(\phi(0)-\phi(u))/\sigma\).
One has
\(\phi(0)-\phi(u)\le4\phi(0)(\Phi(u)-1/2)^2\).
Indeed the derivative of
\(e^{-u^2/2}-4\Phi(u)(1-\Phi(u))\) has the sign of
\(4\phi(0)(2\Phi(u)-1)-u\). The derivative of the
latter expression decreases from \(4/\pi-1\) to \(-1\).
Thus the first function increases and then decreases
to zero. Reflection covers negative \(u\).
The bound \(4/(\pi a)\le3/2\) gives the claimed
diagonal cost, where \(a=\sigma/e\).

In (CT3) the sign expectation on \(s\ge R\)
is at least \(eR/5\). On pairs with profile
difference at most \(e\), Cauchy--Schwarz bounds the
right side by \(\sqrt{e\mathcal B V}\). The other
pairs cost at most \(\mathcal B/2\).
Consequently
\(\mathcal B\ge eV\min(R^2/100,R/5)\).
For \(R\ge500\), the binary graph deficit is therefore
at least \(\mathcal B/50+eV/2\). This last inequality
retains a portion of the profile energy after paying the
negative diagonal term.

**Merges and reserve.** On each tube let \(L_H\) be its
halfspace-reference regret, \(V_j,\mathcal B_j,W_j\)
the squared profile, profile energy, and
\(q_R\)-weighted sorting slack for merge \(j=0,1\),
and \(M=\int q_R(s)m(s)d\gamma_1(s)\) its weighted
third-label mass. The two merges averaged as in (CT5)--(CT6)
give a deficit at least
\[
 (\mathcal B_0+\mathcal B_1)/100
 +e(V_0+V_1)/4+ W_0+W_1+M .
\]
The compression estimate in (CT10), using the explicit
binary diagonal bound, gives a deficit at least
\(2(1-\lambda_1(R))L_H-(3/4)e(V_0+V_1)\).
Here \(1-\lambda_1(R)\ge e^2R^2/32\) by the displayed
formula in (CT10) and \(eR\le1/3\). Take weight \(1/8\)
on compression and \(7/8\) on the merge bound.
The resulting coefficients on the profile energy,
\(e(V_0+V_1)\), \(W_0+W_1+M\), and \(e^2R^2L_H\)
are respectively at least \(7/800,1/8,7/8,1/128\).

**Changes of reference and mixed interactions.** In
(CT7), \(q_0(s)/q_R(s)\le \exp(-R^2/(4\sigma^2))\)
for \(r\ge7/8\). Let \(\overline L_s\) be the
average of the two merged regrets in the fiber.
The absolute linear error in twice the regret is at
most \(4\exp(-R^2/(4\sigma^2))\sum_i J_i\), with
\(J_i=\int q_R(s)(\overline L_s+m(s))d\gamma_1(s)\).
The unweighted simplex regret \(L_O\) is at most
twice the sum of the halfspace-reference regrets,
since incident transfers have the relative error
\(q_0\) and a spectator transfer has halfspace
regret at least \(1/2\).

In (CT8) the slice constant can be taken to be \(120\).
For the part of an incident transfer with \(|t|\le\sigma\),
use \(\phi(t)\ge1/3\),
\(|B_r(t)|\ge\min(|t|/\sigma,1)/3\), and
\(\int |t|dt\ge l^2/4\) on any set of length \(l\).
The squared conjugated defect integral on that part
is at most \(36\sigma\overline L_s\).
On the far incident and spectator parts use
Cauchy--Schwarz on the interval of length \(2\eta s\),
with \(\eta=1/16\). Their squared bounds are at
most \(s\overline L_s\) and \(sm(s)/4\).
The sum of the three contributions gives (CT8)
with the stated constant. The kernel separation
exponent \(a\) in (CT9) can be taken to be \(1/3\)
since \(r(1-\sqrt2/16)^2/2>1/3\).
Also
\[
 q_R(s)\ge \frac{\exp(-s^2/(2\sigma^2))}{12(1+s/\sigma)}.
\]
Integrating the standard Gaussian over the interval
from \(x=s/\sigma\) to \(x+1/(1+x)\) proves this.
The auxiliary integral in (CT9) is then bounded by
\(420\sigma^2 \exp(-R^2/(12\sigma^2))\), since
\(\int_0^\infty(1+t)^2e^{-t^2/12}\,dt<35\).
Summing the off-diagonal pairs of rays costs at most
twice the sum of the squared one-ray bounds.
The mixed interaction and reference errors together
are at most \(18000 \exp(-R^2/(12\sigma^2))\sum_i J_i\).

The sorted regret satisfies \(L_s^*\le5p(s)^2/\sigma\)
by integration over the threshold strip for
\(|g(s)|\le1\) and by \(|p|\ge1/5\) otherwise.
Thus \(J_i\le (W_0+W_1)/2+M+5(V_0+V_1)/(2\sigma)\).
For the parameters of (QJ5),
\(18000\exp(-R^2/(12\sigma^2))\le e\sigma/100\),
for example using \(\exp(-x)\le2/x^2\).
Absorb these errors in the squared-profile and
weighted slack terms. The regret reserve is at least
\(e^2R^2 L_O/256\), and every other coefficient
also exceeds \(1/256\). This proves (QJ5).

At \(R=500\) the coefficient \(15/R^2\) of the
quadratic annular cutoff is \(0.00006\). Thus the
leading annular penalty is smaller than the explicit
exterior and core coercivity constants.
[The full relative error budget](THREE_CELL_NEAR_ONE_RELATIVE_ERROR_BUDGET.md)
makes the comparison effective under explicit chart and
confinement hypotheses. Matching arbitrary maximizers to
those hypotheses remains open. The conditional cutoffs
(QJ3) and (QJ15) apply to whole defects supported on a
fixed noise-scale ball.

[The directed scalar checker](check_three_cell_quantitative_junction.py)
verifies the numerical margins and the stated choices of constants.
Replay it with `.venv/bin/python research/plurality-stability/check_three_cell_quantitative_junction.py`.
