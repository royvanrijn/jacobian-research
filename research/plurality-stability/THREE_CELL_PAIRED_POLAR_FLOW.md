# One polar comparison across radii at finite Gaussian noise

Optimizing two circles separately can give a strict false gain even
with the full angular kernel [AK3](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md#the-exact-independent-pair-envelope-can-exceed-the-simplex).
The following tests use one radial price field on the plane. Its
differences pay for radial transport and reduce the credit available
for angular interfaces. They work for arbitrary measurable labelings,
including disconnected sections and missing labels.

* PPF1–PPF2 give a finite test on the **original widths** at every
  angle in the middle gap. PPF3 excludes an open family of profiles.
* PPF4–PPF5 give a second test on **blurred widths** without the
  minimum-ratio hypothesis or a perimeter bound. It recovers the full
  leading cost at the translated core in AK3.
* Neither comparison proves a new unrestricted interval. The unresolved
  case includes small changes of the widths of a tripod. PPF6
  quantifies an obstruction for every radial price field.

Write \(r=\cos\theta,\ N=N_A(\theta)=1-S_r(A)\),
\(W=2N-N_A(2\theta)\), \(k=\sqrt{\pi/2}\).
Use \(p_i(R)\) for the circular mean of the indicator of label \(i\)
of a planar partition \(A\). Put \(w(R)=e^{-R^2/2}/(2\pi)\),
\(d\nu=2\pi Rw\,dR\) and \({\rm TV}(p,q)=\|p-q\|_1/2\).
Perimeter counts each interface once, so the regular tripod costs
\(P_*=3\int w\,dR=3/(2\sqrt{2\pi})\).

## PPF1. Seven choices at each radius

Choose bounded locally Lipschitz radial prices \(\lambda_i\) with
oscillation at most one across labels. Take
\(L_i=(R-1/R)\lambda_i-\lambda_i'\) bounded. Define
\[
 a_{ij}=\sqrt{1-(\lambda_i-\lambda_j)^2},\qquad
 d_{ij}=\min(a_{ij},a_{ik}+a_{kj}),\qquad
 l_i=(d_{ij}+d_{ik}-d_{jk})/2
\]
for distinct indices. The shortest path distances satisfy
\(d_{ij}=l_i+l_j,\ l_i\ge0\). Let \(T_S=0\) on singletons and the
empty set, and \(T_S=2\sum_{i\in S} l_i\) otherwise. This is the
shortest closed tour visiting the labels in \(S\).

For \(C\ge0\) set
\[
 H_C(p,R)=\min_{\varnothing\ne S\subset\{1,2,3\}}
 \left\{\frac{T_S}{2\pi R}+
  \sum_i p_i\min_{j\in S}(L_j+C\,1_{i\ne j})\right\}.
\]
For \(0<\theta<\pi/4\) and balanced \(A\),
\[
 \int H_C(p,R)\,d\nu
 \le k\cot\theta(N+72W)+\tfrac43 C N .                     \tag{1}
\]
Every price field tests the same partition. In particular at the
[minimum ratio RR8–RR9](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
throughout the remaining middle the right side is at most
\[
                 P_*+5.43\tan\theta+.637 C\theta.           \tag{2}
\]
Indeed \(W\le W_T\le.0601\tan^2\theta\) by
[RR12](THREE_CELL_RANK_ROUNDING.md#a-uniform-bound-from-the-simplex).
The mean number of tripod ray crossings during Gaussian rotation
gives \(N\le N_T\le 3\theta/(2\pi)\). Each line has expected
\(\theta/\pi\) crossings by uniform phase, half on its ray by reflection.

**Proof.** Let \(B\) have finite Gaussian perimeter with widths \(q\).
On an interface between \(i,j\) the radial component of its oriented
unit normal multiplied by the signed price difference, plus the
absolute angular component multiplied by \(d_{ij}\), is at most one
by Cauchy–Schwarz. Orient toward \(i\) for price \(\lambda_i-\lambda_j\).
Integrating the radial part against the indicator derivatives gives
\(\int L\cdot q\,d\nu\) by Gaussian integration by parts. Cutoffs at
zero and infinity have vanishing cost by the bounded prices and
Gaussian circle lengths. For the angular part the
[PF1 slicing formula](THREE_CELL_POLAR_PERIMETER_FLOW.md#polar-flux-and-a-perimeter-lower-bound)
counts jumps on a.e. circle. Their cyclic walk costs at least
\(T_{\operatorname{supp}q}\). This also works for singular radial
derivatives, since the radial test used the whole interface. Hence
\[
 P(B)\ge \int (L\cdot q+T_{\operatorname{supp}q}/(2\pi R))\,d\nu.
\]
At each radius \(H_C\) is the infimum of this integrand plus
\(C\,{\rm TV}(p,q)\) over the simplex. Indeed the minimum cost of
moving \(p\) to \(q\) at unit price per changed label is TV. Allow
destinations in \(S\), then each source chooses a cheapest destination.
Unused destinations can be deleted since tours are monotone. In
particular \(H_C\) is \(C\)-Lipschitz in TV.

Use [RR1](THREE_CELL_RANK_ROUNDING.md) to choose random \(B\).
Its expected perimeter is at most the first term of (1). Its expected
integrated TV from \(p\) is at most the expected probability of a label
change, bounded by \(4N/3\). This proves (1).

## PPF2. A simultaneous bound on all radial deviations

Put \(V=\int{\rm TV}(p,\mathbf1/3)\,d\nu\). For any \(K\ge0\)
define the loss from cheap label deletions
\[
 D_K=\int w\max\{0,\ 1-2\pi RK\min_i p_i,\
                 3-2\pi RK(1-\max_i p_i)\}\,dR .
\]
At a minimum ratio as in (2), for every \(0<s\le .8\),
\[
 s V\le .25s^2+D_K+5.43\tan\theta+.637(K+2s)\theta .         \tag{3}
\]
Thus one can optimize \(K\) and \(s\) separately after moving the
linear term in \(s\) to the left. If \(p_i\ge m>0\) a.e. then
\(D_K\le9/(16\pi^2 K m)\) for \(K>0\), by integrating
\((3-4\pi R K m)_+/(2\pi)\). Formula (3) also applies without a floor.

Take \(g_i=1_{\{p_i>1/3\}}\), write bars for radial expectations,
and solve \(L_i=s(g_i-\bar g_i)\) by
\[
 \lambda_i(R)=\frac{s}{R e^{-R^2/2}}
           \int_R^\infty (g_i-\bar g_i)\,d\nu .
\]
Each price is bounded. Its differences have magnitude at most
\(2s(1-e^{-R^2/2})/R\le s\), by splitting at \(R\) and using
the range of \(g_i-g_j\). For the last inequality the derivative of
\(R-2+2e^{-R^2/2}\) need not be positive. Instead for \(0<R<2\)
use \(-\log(1-R/2)\ge R^2/2\), whose difference has derivative
\((R-1)^2/(2-R)\). For \(R\ge2\) it is immediate.
All \(a_{ij}\ge.6\), hence no shortening occurs. Compared with zero
prices the tour loss for any subset is at most
\(2s^2/(1+\sqrt{1-s^2})\). For three labels the sum of the three
squared differences is at most \(2s^2\), and for two labels count
the same edge twice. Its integral against \(w\) is below \(.25s^2\).
With \(C=K+2s\) the oscillation of \(L\) consumes at most \(2s\)
per changed label. Each omitted label still costs \(K p_i\), giving
exactly the displayed deletion allowance at zero prices. Finally
\(\int L\cdot p\,d\nu=sV\) by balance. Apply (1)–(2).

## PPF3. A finite exclusion using both directions

For every real phase \(\phi\), let
\[
 u=\max(.2,\min(R,2.6)),\quad x=.18\sin(4\log u+\phi),\qquad
 p^0=(1/3+x,1/3-x,1/3).
\]
There are balanced phases by linearity in sine and cosine.
No minimum-ratio witness with \(\theta\le.003\) can satisfy
\(\int {\rm TV}(p,p^0)\,d\nu\le.00043\), in any labeling.
The central example has radial cost alone below .54, and the
zero-price angular tour alone gives exactly \(P_*\).

Let \(\chi\) rise linearly from zero to one on \([.2,.35]\), equal
one through \(2.35\), then fall linearly to zero at \(2.6\), vanishing
elsewhere. Set \(s=.85,\ h=s\chi\cos(4\log R+\phi)\),
\(\lambda=(h/2,-h/2,0)\), and \(C=41\).
On \(R\ge.2\),
\[
 \operatorname{osc}L+1/(\pi R\cdot .15)
 \le s(2.6+5+1/.15+20)+1/(\pi\cdot .2\cdot .15)<41 .
\]
The bound on \(L\) uses its support. Since all widths exceed .15, a
missing label costs enough to cover the loss of up to two units of
tour per deletion (at most three for two deletions). Hence the
infimum defining \(H_C(p^0,R)\) is attained at \(q=p^0\) there.
For smaller radii use \(H_C\ge0\).

The tour is \(\sqrt{1-h^2}+2\sqrt{1-h^2/4}\ge3-.95h^2\) by
rationalizing both deficits. With \(B=2\pi\cdot .18\cdot4\) and
\(v=4\log R+\phi\), integration by parts gives
\[
 \int H_C(p^0,R)\,d\nu\ge
 P_*-\frac{3\cdot .2}{2\pi}+
 (sB-.95s^2)\int_{.35}^{2.35} w\cos^2 v\,dR>.712 .
\]
The bound (2) is below .694, and \(41\cdot .00043<.018\).
In contrast the radial term by itself is at most
\(B\int_{.2}^{2.6} w|\cos v|\,dR<.54\) for every admissible price
field, using Cauchy–Schwarz. To replay run
[the scalar checker](check_three_cell_paired_polar_flow.py) with
Python and python-flint, assertions enabled. On each interval it
encloses the integral of \(w\cos^2 v\) uniformly over phase using
half the mass plus or minus half the modulus of the integral of
\(w\exp(8i\log R)\), with directed boxes on 4096 equal subintervals.

## PPF4. A direct triangle test for ordinary partitions

This alternative removes the \(72W\) term and the need for rounding,
at the price of explicit smoothing errors. Use the diameter-one
support function from [Chambolle, Cremers and Pock, Proposition 3.3
and (29)–(30)](https://cvg.cit.tum.de/_media/spezial/bib/chambolle_et_al_siims12.pdf)
for equal local interface costs,
\[
 \Psi(\nabla u)=\max_{|\xi_i-\xi_j|\le1}\sum_i\xi_i\cdot\nabla u_i .
\]
The following finite Gaussian estimate uses a modification of the
[tripod triangle argument](THREE_CELL_TRIANGLE_NONLOCAL_TRIPOD.md#three-point-calibration-for-the-isotropic-kernel)
allowing a different, possibly degenerate maximizing triangle at
every test point.

Let \(G_t\) denote the planar density of \(\gamma_t=N(0,t^2 I)\),
\(e=\sqrt{2(1-r)},\ a^2=1-e^2/4,\ c=1/k\).
For \(0<\ell<1,\ b^2=1-\ell^2\), smooth the indicator vector \(f\)
to \(u=G_\ell*f\). For any \(0<r<1,\ M>0\), put
\[
 A_M=a^2\exp(e^2M^2/(8a^2)),\quad
 B_M=1+\frac{eM}2(kb/\ell+M)+\frac{e^2M^2}{8\ell^2},
\]
\[
 J_M=\sqrt2\,e^{-M^2/4}
 \left[1+\frac{e\sqrt2}2(kb/\ell+\sqrt2)
             +\frac{\sqrt8\,e^2}{8\ell^2}\right],
\]
where the negative exponential uses the natural base. Then
\[
 ce\int\Psi(\nabla u)\,d\gamma_b
 \le A_M B_M N+J_M+\frac{k\sqrt6}{4}(e/\ell)^3.               \tag{4}
\]

**Three sides.** Fix \(x\) and choose an extreme maximizing tuple
after fixing one vector at zero, possible by compactness and
\(\sum\nabla u_i=0\). Its unit-distance graph is connected, since
a component avoiding the fixed vector could otherwise move slightly
in both directions. Relabel and translate so \(\xi_1=0\), and
\(\xi_2=n_2,\xi_3=n_3\) are units separated by \(\alpha\le\pi/3\).
For endpoints \(Q=w-z/2,\ R'=w+z/2\) write
\[
 D(w,z)=1_{A(Q)\ne A(R')},\qquad
 P(w,z)=\sum_{j=2,3}\operatorname{sgn}(n_j\cdot z)
                          [f_j(R')-f_j(Q)].
\]
Both functions are unchanged by reversal. On the unoriented circle
of bearings the signs differ on an interval of length \(\alpha\).
Elsewhere \(P\le D\). Ignore boundary directions of measure zero.
On that interval orient the side to make the first sign positive.
The only excess is one when the labels are \(3,2\) in order.

Complete the equilateral triangle toward \(n_2+n_3\), calling the
third vertex \(V\). Both bearings toward \(V\) have positive dot
products with both normals. Indeed they are at angles \(\pm\pi/6\)
from the perpendicular to the base toward \(V\), and each normal is
within \(\alpha\) of this perpendicular. The two sets of unoriented
side bearings are translates of the base interval by \(\pm\pi/3\).
All three intervals are disjoint up to endpoints. In the excess
case, if \(V\) has label 2 or 3 the side from the other label has
\(D-P=1\). If it has label 1 both sides have \(D-P=2\).

At each length charge the excess to one such side. The map to its
midpoint and unoriented bearing preserves product measure on each
branch (translate the midpoint at fixed bearing, then rotate the
bearing). No side is used twice. The midpoint moves by \(|z|/2\).
Consequently for \(Z\sim\gamma_1,\ z=eZ\), after integrating in
\(dw\) and averaging over \(Z\),
\[
 \mathbb E\int G_\ell(w-x) P(w,z)\,dw
 \le\mathbb E\int G_\ell(w-x)D(w,z)
 \left(1+\frac{|z||w-x|}{2\ell^2}+\frac{|z|^2}{8\ell^2}\right)dw .
                                                               \tag{5}
\]
Indeed the relative loss in the base weight on moving to the
paying side is bounded by the last two terms by \(1-\exp(-t)\le t\).
If the normals coincide no charge is needed.

**Integration.** The left side before averaging over \(Z\) uses the
signed differences \(u_j(x+z/2)-u_j(x-z/2)\). The expected linear
part is \(ce\Psi\) by the Gaussian signed first moment. Each third
directional derivative is bounded by \(\sqrt6/\ell^3\) by the
Gaussian third Hermite norm. The two central difference errors
together cost at most \(2\sqrt6\,\mathbb E|z|^3/(24\ell^3)\),
giving the last term of (4) since \(\mathbb E|Z|^3=3k\).
This pointwise bound no longer involves the maximizing choice.

Integrate \(x\) against \(\gamma_b\). The resulting \(w\) is standard
normal, and \(\mathbb E(|w-x|\mid w)\le\ell b k+\ell^2|w|\)
by Gaussian conditioning. On \(|w|,|Z|\le M\) this gives \(B_M\),
and \(G_1(w)/G_a(w)\le A_M\). With midpoint law \(\gamma_a\)
independent of \(Z\), the disagreement is exactly \(N\).
On the complement use \(D\le1\) and Cauchy–Schwarz. The square root
of its probability is bounded by \(\sqrt2\exp(-M^2/4)\). The
\(L^2\) norm of the conditional factor is bounded by the bracket
in \(J_M\) by independence and the second and fourth radial moments
2 and 8. This proves (4).

## PPF5. Read the smoothed test using only widths

Let \(q\) be the circular means of \(u\). Equivalently convolve
the radial extensions of \(p\) by \(G_\ell\), since rotations
commute with this convolution. Put \(w_b(R)=G_b((R,0))\).
Use any measurable radial prices of oscillation at most one
(in a bounded gauge), and select any measurable subset \(S(R)\)
of the labels, possibly empty. Require
\(K_0=\sup_{R,i\in S(R)}1/(\pi R q_i(R))<\infty\), taking zero
for no selections. Then
\[
 \int w_b(2\pi R\lambda\cdot q'+T_S)\,dR
 \le \frac{A_MB_M N+J_M+(k\sqrt6/4)(e/\ell)^3}{ce}
       +K_0\left\lceil\frac{\arccos(1-\ell^2)}{\theta}\right\rceil N .
                                                               \tag{6}
\]

Indeed the vectors \(\lambda_i e_R+\eta_i e_\varphi\) with
\(|\eta_i|\le l_i\) are admissible in \(\Psi\). The radial term
integrates as displayed, and the angular term pays the variation
of the loop \(u(R,\cdot)\) in the seminorm
\(\sum l_i|\Delta u_i|\). Its distances on simplex vertices are
\(d_{ij}\le1\). For each selected \(i\) some point on the circle
satisfies \(1-u_i\le \overline{u_i(1-u_i)}/q_i\) by averaging
with density \(u_i/q_i\) relative to uniform angle. Detouring to
the vertex there and back costs at most twice this quantity.
Thus the tour can be charged with integrated loss at most
\(K_0\int(1-|u|^2)\,d\gamma_b\). By taking two independent
Gaussian perturbations of the same center, this last integral
without \(K_0\) equals \(N_A(\arccos(1-\ell^2))\).
Subdivide that Gaussian rotation into the indicated number of equal
angles and use the union bound and monotonicity of disagreement on
\([0,\pi/2]\) by nonnegative Hermite weights. Now apply (4).

### Sharpness tests and remaining loss

For a fixed locally Lipschitz width profile, take \(\ell=\sqrt e\),
\(M=\sqrt{12\log(1/e)}\) as \(e\downarrow0\).
Then \(A_MB_M\to1,\ J_M+(k\sqrt6/4)(e/\ell)^3=o(e)\).
Along any sequence with bounded \(N/e\) the last term of (6)
vanishes for bounded \(K_0\). First use a compact annulus, setting
prices to zero and selecting nothing outside. Select the labels with
\(p_i\ge\delta>0\) inside. There \(q\to p\) uniformly and
\(q'\to p'\) in local \(L^1\) by Gaussian approximation (localize
with a cutoff, whose outer tail is exponentially small).
Thus \(K_0\) stays bounded. Let \(\delta\downarrow0\) and exhaust
the radii. For the following choices both terms are nonnegative in
the limit, yielding lower bounds on \(\liminf N/(ce)\).

* For \(p=(x,(1-x)/2,(1-x)/2)\) with \(0<x<1\) and
  \(|v|=|\pi R x'|\le\sqrt3\), take
  \(\lambda=(v/\sqrt{1+v^2},0,0)\). The angular sides are
  \(1,1/\sqrt{1+v^2},1/\sqrt{1+v^2}\) and require no shortening.
  The sum with the radial term is \(1+2\sqrt{1+v^2}\). At \(x=0\)
  take zero prices for cost 2, and at \(x=1\) for cost zero.
  This matches [PF2–PF3](THREE_CELL_POLAR_PERIMETER_FLOW.md#exact-leading-stability-over-all-realizations-of-a-profile)
  in this range. In AK3 the translated slope starts at \(\sqrt3\)
  and decreases, and the interpolation and repair slopes are smaller
  for large fixed \(M\) of that construction and small core radius.
  The balanced consecutive realization attains this perimeter and is
  not a centered tripod, so its cost strictly exceeds \(P_*\) by
  [Gaussian multi-bubble uniqueness](THREE_CELL_NEAR_ONE.md).
  Thus (6) rejects **all** realizations of each such fixed profile
  sufficiently near one even where the full pair envelope fails.
* For positive widths and \(2\pi R p'=(B,-B,0)\) take
  \(\lambda=(s/2,-s/2,0)\). The supremum over \(|s|\le1\) is
  \[
   \sup_s\{sB+\sqrt{1-s^2}+2\sqrt{1-s^2/4}\}
   =\min_y\{\sqrt{1+(B-y)^2}+2\sqrt{1+y^2}\}.
  \]
  The support inequalities for each square root give one direction.
  At the minimizing \(y\) equality holds with
  \(s=(B-y)/\sqrt{1+(B-y)^2}=2y/\sqrt{1+y^2}\).
  This is the common-partition cost in
  [OT5–OT6](THREE_CELL_OPPOSITE_TRANSFER_ANGULAR_LIMIT.md).
  For varying profiles the raw derivative cannot replace \(q'\) in
  (6), as the oscillating sequence in OT8 warns.

At constant equal widths (1) with zero prices gives at most \(P_*\)
on the left, while (2) allows positive slack even as the widths
approach equality. More generally the integrated radial term at
those widths vanishes for every price field and the tour is at most
three. Closing the gap needs a comparison of the rounding or blur
loss **relative to the tripod**, or an independent rigidity argument
in this residual class. The tests here give no uniform sign there.

## PPF6. A uniform obstruction even after price optimization

Consider these two necessary width tests for a witness in the middle.
In (1) substitute \(N=N_T,\ W=W_T\) on the right, and in (6)
substitute \(N=N_T\). These are the simplex ceilings from RR8–RR9.
**Every profile** with
\[
             \|p(R)-\mathbf1/3\|_2\le .4e\quad\text{a.e.}       \tag{7}
\]
passes both tests for every choice of prices, deletion cost, blur,
truncation and retained labels. This concerns the relaxed tests.
It does not assert that a realization attains the assumed ceilings.
In particular even simultaneous nonnegative combinations of these
width tests cannot close the middle.

For (1) compare with constant equal widths in the infimum. This
gives at most \(P_*+.4Ce\), since the integral of each \(L_i\)
vanishes and TV for three labels equals the largest absolute
coordinate difference. Throughout the gap \(\theta<.37\).
The formula for \(N_T''\) in
[RR12](THREE_CELL_RANK_ROUNDING.md#a-uniform-bound-from-the-simplex)
gives \(N_T\ge3\theta/(2\pi)-.08\theta^2\), so \(4N_T/3>.4e\).
Also \(W_T\ge .009\theta^2\). Indeed take independent standard
planar \(X,Z\) and the three observations
\(\cos\theta\,X\pm\sin\theta\,Z,\ X\) with \(X\) in the middle.
On three distinct labels the triangle inequality for disagreement
has slack one. Given the central label, require the direction of
\(Z\) within \(\pi/12\) of either perpendicular to its sector
bisector, and \(|X|<\tan\theta\,|Z|/4\). The two endpoints land in
the other two sectors since \(\arcsin(1/4)<\pi/12\). This has probability
\(\tan^2\theta/[6(16+\tan^2\theta)]>.009\theta^2\).
Consequently \(k\cot\theta(N_T+72W_T)>P_*\), using
\(\theta\cot\theta\ge\cos\theta\ge1-\theta^2/2\).

For (6) write \(\lambda^0=\lambda-\mathbf1\sum_i\lambda_i/3\)
and use the **tripod** blur \(u_*\) at the same scale. Let
\(U=\sum_i\int|\partial_\varphi u_{*,i}|\,d\varphi/2\) and
\(D=1-\overline{|u_*|^2}\) on a circle. The tour argument at
zero prices gives \(U+6D\ge3\). For nonempty selections we claim
\[
       T_S+\tfrac34|\lambda^0|^2\le U+2\pi R K_0 D.             \tag{8}
\]
For all three labels \(K_0\ge3/(\pi R)\) and the unshortened
tour loses at least \(\sum_{i<j}(\lambda_i-\lambda_j)^2/2
=3|\lambda^0|^2/2\). For two retained labels their lesser width
in \(q\) is at most \(1/3+.4e/\sqrt6<.4\) by (7), preserved by
averaging. Hence \(2\pi R K_0\ge5\) and the right side is at
least \(2.5\). The left side is at most \(2+.75(2/3)\) by the
oscillation constraint. For one retained label \(2\pi R K_0\ge2\)
suffices. This proves (8) for nonempty selections.

By differentiating the Gaussian kernel against the deviations in
(7), \(|q'|\le .4e c/\ell\). Completing a square in (8) gives
\[
 2\pi R\lambda\cdot q'+T_S
 \le U+2\pi R K_0 D+(2\pi R |q'|)^2/3 .                        \tag{9}
\]
For an empty selection (9) holds too. Indeed
\(U\ge\min(R/\ell,1)\). For each sector compare its probabilities
at opposite points on its bisector. Write it as
\(x_1\ge|x_2|/\sqrt3\). With \(Y=|Z_2|/\sqrt3\) and \(\phi\)
the univariate standard density, the difference is
\(\int_0^{R/\ell}\mathbb E[\phi(Y-t)+\phi(Y+t)]\,dt\).
Through \(t=1\) the integrand is at least
\(2\exp(-1/2)\mathbb E\phi(Y)=\sqrt3\exp(-1/2)\phi(0)>1/3\).
Sum the three differences and use half the circular variations.
Thus for \(R\ge\ell\) the cost \(.75|\lambda^0|^2\) is covered,
and for \(R<\ell\) the entire radial term is below \(R/\ell\)
by the derivative estimate and \(e<.37\).

After integration against \(w_b\), the quadratic term in (9) costs
at most
\[
 \frac{4\pi^2 b}{6\sqrt{2\pi}}(.4e c/\ell)^2
   <\frac{k\sqrt6}{8c}\frac{e^2}{\ell^3}.
\]
This much slack is always available in (4) applied to the tripod.
Indeed for indicators one can halve its Taylor error by subtracting
\(1/2\) before bounding the third derivative. The integral of \(U\)
is bounded by the integrated tripod support function with zero radial
prices. The integral of the \(D\) term is bounded by the last term
of (6) for the tripod by rotation subdivision. This proves the
obstruction simultaneously for all choices.

For comparison, [WT1](THREE_CELL_WIDTH_TRACE.md#wt1-two-sufficient-conditions)
already handles sufficiently small widths or sufficiently regular
increments. The interval between those sufficient conditions and
(7) calls for a *relative* error estimate. For instance at .98
the radius in (7) is .08 whereas the uniform amplitude condition
in WT1 is .00005. Increasing the number of radial price fields
in these two tests cannot remove this discrepancy.

### Halving the Taylor allowance

One should use the factor \(1/2\) improvement just described in
(4) and (6) in computations. Even after that change, PPF6 still
applies with \(.3e\) instead of \(.4e\) in (7). Indeed the exact
third derivative norm constant before centering is
\(\mathbb E|Z_2^3-3Z_2|=2\phi(0)+8\phi(\sqrt3)<1.52\) by integrating
over the intervals separated by the zeros. Thus the remaining
slack in (6) has coefficient at least
\(k(\sqrt6-1.52)/(8c)\) on \(e^2/\ell^3\), exceeding
\(4\pi^2(.3c)^2/(6\sqrt{2\pi})\). This still leaves a radius
of .06 at correlation .98.
