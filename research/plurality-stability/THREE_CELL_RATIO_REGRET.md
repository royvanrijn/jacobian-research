# Linear regret from the simultaneous disagreement tests

Let \(A\) be an ordinary balanced planar Gaussian three-cell maximizer
at \(r=\cos\theta\), and \(T\) the centered regular simplex. Write
\(h=\sin\theta,\ e=2\sin(\theta/2),\ f=\phi(0),\ P_*=3f/2\),
with \(\phi,\phi_2\) standard Gaussian densities in one and two
dimensions. Perimeter \(P\) counts each interface once with density
\(\phi_2\). Put
\[
 N_A(t)=1-S_{\cos t}(A),\qquad W_A=2N_A(\theta)-N_A(2\theta).
\]
Use \(C_i(A)=\int_{A_i}x\,d\gamma_2\), \(W_1(A)=\sum_i|C_i(A)|^2\),
and \(\delta_A=P_*^2-W_1(A)\). In any regular frame the three
vectors \(c_i\) are the unit bisectors divided by \(\sqrt3\).
Minimize the linear regret over these frames.
\[
 L(A)=\min_c\int (\max_j c_j\cdot x-c_{A(x)}\cdot x)\,d\gamma_2 .
\]

## Results

In the band \(10^{-13}\le\theta\le10^{-9}\) the following hold.

* **MR1.** If \(W_A\le W_T\) then \(\delta_A\le3330\theta\)
  and \(L(A)\le4200\theta\).
* **MR2.** Under that two-step bound there is exactly one adjusted
  triple tie in the plane. It lies in \(B_{.14}\), is regular and
  has three proper arms of distinct fixed tags. Other binary
  components are allowed.
* **MR3.** If also \(S'_r(A)\le S'_r(T)\) at fixed partitions,
  then \(\delta_A\le14h\) and \(L(A)\le17h\) before the final
  rigidity argument. That argument forces \(A=T\) up to symmetries
  and null sets.

A [weighted junction count (MR4)](#a-necessary-sum-over-trivalent-junctions-at-larger-angles)
also applies through \(\theta=10^{-8}\). Its combination with
[MR5](#bounding-the-junction-sum-without-separation) extends
rigidity under both comparisons through \(1.2\cdot10^{-9}\).

Thus by MR1–MR5, [AA1](THREE_CELL_ARM_ALIGNMENT.md) at the smaller angles and
[RR8–RR9](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests),
any failure of optimality or uniqueness forces a nonsimplex
minimum-ratio witness with
\[
                 1.2\cdot10^{-9}<\theta<\arccos(.90264).
\]
Indeed at such a minimum the same \(A\) has derivative
\(\alpha S'_r(T)\) and \(W_A\le\alpha W_T\), where
\(0<\alpha\le1\) is the minimum ratio. Also, for every
\(0<t\le1.2\cdot10^{-9}\), failure anywhere in \(0<u\le t\) would force
a **strict** value failure somewhere in \(t<u\le2t\).
As in [UA4](THREE_CELL_UNIFORM_ARM_COMPARISON.md), maximize
\(N_T(u)-N_A(u)\) up to \(t\), choosing a nonsimplex maximizer
if the maximum is zero and there is a tie. The known upper
correlation interval and planar reduction give attainment.
The left derivative at that angle gives the derivative sign.
Consequently the two-step bound fails, so the gap more than
doubles at \(2u\), which must exceed \(t\).
The unrestricted intervals in the [coverage table](THREE_CELL_COVERAGE.md)
remain unchanged.

The first comparison below works directly with the unequal masses
of a rounding. Balance of the original labels also allows prices in
a dual estimate for the centroid matrix. Once the resulting regret
has separated the three sectors, the derivative controls perimeter
a second time. This time one can keep the interaction **between**
the three arms to recover part of the length lost at their starts.

## A perimeter comparison without mass repair

For a finite-perimeter comparison partition \(B\) write
\(D=\gamma_2(A\ne B)\), \(D_1=\int_{A\ne B}|x|\,d\gamma_2\).
For \(D\le .001\),
\[
 \delta_A\le 600(P(B)-P_*)+20000D^2+1.7D_1 .                    \tag{1}
\]
If \(P(B)>1\) this is immediate. Otherwise choose the translated
simplex \(T+z\) with the masses of \(B\). The inverse estimate
[ER6](THREE_CELL_EDGE_EXACT_ROUNDING.md#a-lower-perimeter-bound-for-the-selection)
gives \(|z|\le3\sqrt2 D\). In
[Heilman, Problem 1.4, Theorem 1.5 and Lemma 3.2](https://link.springer.com/article/10.1007/s00526-026-03408-z)
take three positive masses in dimension two. In the penalty each
centroid has the same vector \(z\) subtracted, since the displacement
is divided by the cell mass before integration. The extra \(3|z|^2\)
therefore cancels by zero total centroid. Dividing the surface
normalization by \(\sqrt{2\pi}\) gives
\[
 W_1(T+z)-W_1(B)\le(600+200|z|^2)(P(B)-P(T+z)).
\]
The translated perimeter is at least \(P_*e^{-|z|^2/2}\)
by Jensen on the three rays, whose combined first moment vanishes.
The assigned linear score of the translated tripod equals this
perimeter by Gaussian divergence. Hence \(W_1(T+z)\ge P(T+z)^2\)
by Cauchy–Schwarz. Finally \(\|C(A)-C(B)\|_F\le\sqrt2 D_1\) and
each centroid norm is at most \(P_*\) by the planar support
formula [RR13](THREE_CELL_RANK_ROUNDING.md#the-score-area-and-its-multiplicity),
which needs no balance. These bounds give (1).

### Applying the two-step inequality

Use the random partition \(B\) of
[RR1](THREE_CELL_RANK_ROUNDING.md#the-threshold-law).
With \(N_A(\theta)\le N_T(\theta)\le3\theta/(2\pi)\),
\(W_A\le W_T\le.061\theta^2\) and \(\theta\cot\theta\le1\), it gives
\[
 \mathbb EP(B)\le P_*+5.51\theta,\qquad \mathbb ED\le.64\theta .
\]
For the linear moment, \(\mathbb ED_1\le11\mathbb ED+
(11+1/11)e^{-60.5}<7.1\theta\).

We need control of the second moment of \(D\). Discard levels
below \(10^{-24}f\) in the uniform level law of RR1. On every
remaining outcome, a changed point \(x\in B_{11}\) must have a
different strict winning label somewhere within \(12h\) of \(x\).
Indeed \(11(1-r)/h\le11h\). Otherwise any other posterior
is at most \(\exp(-(12-11h)^2/2)\). Its eligibility height
is at most twice this by the majority branch of RR1, since
\(s\le1.5 b\) there for second score \(b\) and \(G(s)\le s\).
This is below the retained level. Almost every original point
is a strict winner, so the segment to the other point contains
an adjusted tie. At that tie the greatest score is at most \(1/2+.30h\)
by [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region).
In a radius-\(h/2\) disk about the tie every score is below .71,
since each has Lipschitz constant at most \(f/h\) by the Gaussian
centroid bound. Thus the original conditional disagreement \(d_A\)
is at least .29 there. Integrate
\[
 1_{\{A\ne B\}}(x)\le
 \frac{\int_{B_{12.5h}(x)} d_A(y)\,dy}{.29\pi(h/2)^2}
 \qquad(|x|\le11)
\]
against \(\gamma_2\), exchanging the integrals. The density ratio
is at most \(e^{301h}\), giving \(D\le1100\theta+e^{-60.5}
\le1101\theta\). Thus the retained contribution to
\(\mathbb ED^2\) is at most \(1101\theta\cdot.64\theta\).
Average (1) on those outcomes only. On the discarded outcomes
use \(\delta_A-600(P(B)-P_*)\le361\), so the additional cost
is at most \(361\cdot10^{-24}\). This proves \(\delta_A\le3330\theta\).

## A balanced estimate for the polar factor

For every balanced planar partition with \(0\le\delta_A\le
3.45\cdot10^{-6}\) we claim \(L(A)\le1.2\delta_A\).
In a polar-aligned frame write
\[
 C_i(A)=((P_*-L)I+yE)c_i,\qquad L=L(A),
 \qquad E^\top=E,\quad \operatorname{tr} E=0,\quad E^2=I,\quad y\ge0 .
\]
Indeed both triples sum to zero, \(\sum c_i c_i^\top=I/2\),
and the polar choice makes the representing matrix symmetric
positive semidefinite. Its trace is twice the assigned score.
Then
\[
 \delta_A=2P_*L-L^2-y^2,\qquad
 4y\le4\sqrt{2P_*\cdot14\delta_A}<.031
\]
by the polar estimate of [RR7](THREE_CELL_RANK_ROUNDING.md#linear-regret-at-the-original-maximizer).

Orient the three differences \(n=c_j-c_i\) cyclically and let
\(\tau\) be each outward unit ray tangent, obtained by a common
quarter turn of the corresponding \(n\). Write \(b_n=\tau\cdot En\).
These three double-angle sines have sum zero and squared sum
\(3/2\). There is a unit vector \(v\) with \(n\cdot v=b_n\) for
all three normals, by their tight frame identity. Put \(\mu=2f\)
and test the balanced assignment against
\[
 Q(t)=\int\max_i c_i\cdot[(I+tE)x-t\mu v]\,d\gamma_2,\qquad 0\le t\le.031 .
\]
The price term averages to zero on \(A\), so
\(P_*-L+ty\le Q(t)\). Also \(Q(0)=P_*,\ Q'(0)=0\), by the
centroids \(P_*c_i\) of \(T\).

For each ray put \(q=|(I+tE)n|\). The contribution to \(Q''(t)\)
is the line integral on the moving ray of
\[
                  ((En)\cdot x-\mu b_n)^2\,\phi_2(x)/q .
\]
Indeed differentiate the active affine branch under the integral,
then move the boundary of each sector. Its normal speed is the
difference of the two slopes divided by \(q\), giving the square.
The common vertex sweeps an area of second order at a fixed
parameter increment. The affine map is uniformly invertible,
and the boundary integrals have Gaussian tails times a polynomial,
justifying truncation and differentiation.

The vertex has norm at most \(.031\mu/.969<.026\).
Write the ray in coordinates along its unit tangent, with coordinate
\(s\) measured from the nearest point of its line to zero.
Its signed normal offset is \(t\mu b_n/q\), and
\((En)\cdot\tau_t=b_n/q\) by the determinant formula.
The squared numerator is therefore \(b_n^2(s/q-\mu+\eta)^2\)
with \(|\eta|\le.026\). On \(s\ge0\), \(\mu\) is the half-normal
mean. The extra interval to the left of zero has length at most .026.
Consequently
\[
 Q''(t)\le\frac{1.5f}{.969}
 \left[\frac{1-2/\pi}{2(.969)^2}
 +\frac12(\mu\cdot.031/.969+.026)^2
 +.026f(.026/.969+\mu+.026)^2\right]<.14 .
\]
Taking \(t=4y\) gives \(L\ge2.88y^2\), so
\(\delta_A\ge(2P_*-14\delta_A-1/2.88)L\).
This gives the claim, including \(y=0\), and proves MR1.

## From the first regret bound to three proper arms

Here \(L\le4.2\cdot10^{-6}\). We give the estimates for
\(e\le10^{-8}\) to allow their use also in MR4. We strengthen the density argument
of [SE1](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
by keeping Gaussian mass throughout the radial integration.
Center at any adjusted winner \(x_0\) of label \(i\), with
\(|x_0|\le R\le3.29\). In \(x_0+ex\) coordinates write
\(U\) for label \(i\), \(E_s=U\cap B_s,\ V(s)=|E_s|\), and
\[
 M(s)=\int_{E_s}\frac{\phi_2(x_0+ex)}{\phi_2(x_0)}\,dx .
\]
Let \(C(s)\) be the joint probability of the ordered pair in
\(E_s\times(U\setminus B_s)\), divided by \(e^2\phi_2(x_0)\),
using these same coordinates. Fix a physical test radius
\(.06\le b\le.20\). For \(5000\le s\le b/e\) put \(t=es\),
\(w(t)=(R+b/2)t\).

By the first stage of SE1, \(V(5000)>100\) (use its second
row with test radius \(10^5e\)). At the first point the
density ratio in \(M\) lies between \(\exp(-w(t))\) and
\(\exp(w(t))\). Conditional on \(x\), the displacement in noise coordinates
is Gaussian of mean \(-e(x_0+ex)/2\) and variance \(1-e^2/4\)
per coordinate. Relative to the standard law its density is
at least \(\exp(-10^{-6})\) through displacement five and
at most \(\exp(10^{-6}+.0001|z|)\) at displacement \(z\).
The internal cut [ILC2](THREE_CELL_INTERNAL_CUT.md#use-the-two-binary-endpoints-to-price-finite-changes)
and the truncated disk bound in SE (1) now give
\[
 3C(s)\ge
 \left[1.36\exp(-1.5w(t)-10^{-6})
        -.6t\sqrt\pi\exp(w(t)/2)\right]\sqrt{M(s)} .
\]
Indeed the crossing term uses \(\sqrt{V(s)}\ge
\exp(-w(t)/2)\sqrt{M(s)}\), and the volume debit is
\(.6eM(s)\), with \(M(s)\le\pi s^2\exp(w(t))\).
Also \(\int_{5000}^S C(s)\,ds\le .411M(S)\) for \(S\le b/e\)
by the outward displacement integration of SE1. The factor
\(\exp(10^{-6})\) still fits the .411 bound.

The bracket is positive. Integrating the differential inequality
for the square root of the integral of the right side, as in
SE (2), gives, with \(q=1.5w(b)\),
\[
 e\sqrt{M(b/e)}
 \ge B(R,b):=\frac{1.36b(1-\exp(-q))/q-.000070
             -.3\sqrt\pi b^2\exp(w(b)/2)}{6(.411)} .
\]
The .000070 covers the omitted interval of length \(5000e\)
and the \(10^{-6}\) exponent loss. For a winning label with
linear depth at least \(d\), the unit Lipschitz bound gives
\(L\ge B(R,b)^2(d-b)\phi_2((R,0))\). Each row below makes this
strictly larger than \(4.2\cdot10^{-6}\).

| \(R\) | \(b\) | Excluded depth \(d\) |
| ---: | ---: | ---: |
| .20 | .06 | .105 |
| 1.30 | .08 | .13 |
| 1.70 | .10 | .159 |
| 2.00 | .10 | .21 |
| 2.40 | .15 | .31 |
| 2.70 | .20 | .48 |
| 3.00 | .20 | .90 |
| 3.15 | .20 | 1.37 |
| 3.26 | .20 | 1.94 |
| 3.29 | .20 | 2.14 |

For every direction within .01 radians of a bisector, the balls
of radius 1.43 centered at distances \(1.85\le s\le1.85/r\)
are pure in its label. Enlarge to radius 1.4301 at distance 1.85.
Through radius 1.30 the wall distances exceed .13 by projection.
Beyond 1.30, at radius \(a\), a lower bound is
\[
 a\sin\left(\pi/3-.01-\arccos
       \frac{a^2+1.85^2-1.4301^2}{2(1.85)a}\right).
\]
It increases on the relevant range and exceeds each depth
ceiling already at the preceding radius. Since PRJ2 gives
price span below \(.285h\), the ball propagation of
[AS (2)](THREE_CELL_AXIS_SEPARATION.md#pure-balls-on-three-directions)
applies with radius 1.43. Thus the balls continue to infinity.

Between any two successive bisectors the opposite label has
depth at least \(\sqrt3|x|/2\), excluding it from radius .139
through 3.29 by the table. As in
[SE2](THREE_CELL_SECTOR_ESCAPE.md#forcing-the-three-directions),
take all material of that label in the wedge past radius 2.
For almost every point there its contracted center is at distance
at least one from the rest of the label. Indeed the radius
exceeds 3.29 and the distance to the bounding rays is at least
1.43 by the pure balls or the radial bound when the projection
is less than 1.85. The same [ILC1](THREE_CELL_INTERNAL_CUT.md)
comparison as in SE2 gives zero mass. The omission therefore
extends to infinity.

For every \(|x|\ge.14\), the \(3h\) ball about \(rx\) lies
above .139 and spans less than .01 radians on either side.
Where it crosses a wedge boundary the bisector strip is pure
above 1.85. Below 1.85 the table excludes the same opposite
label even allowing .01 radians of deviation, using
\((\sqrt3/2-.01)|x|\) at the point being tested.
Thus the same coordinate is missing for both widths of
[RT2](THREE_CELL_RECEIVER_TRANSFER.md#results) up to the
Gaussian tails \(\exp(-9/2)\) and \(\exp(-45/16)\).
The common omission on the outer shell follows with the
same \(1000(1.6h/(1-r))\) radius as SE2. RT2 proves MR2.

## A second perimeter comparison using the derivative

Assume now the derivative inequality. Write
\(J=h\mathcal J_r(A)/(2f)\) with the ordered surface integral
[OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#an-unoriented-surface-bound-from-stability).
By OA2 and [D3](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex),
\[
 J\le N_T'(\theta)/(2f)\le P_*-.075h.                        \tag{2}
\]
For \(P_0\) count the length with Gaussian density in \(B_{11}\)
of the three arms, all proper binary curves, and all loops of
length at least \(20h\). We will show
\[
                         P_0+J_s\le P_*+.0221h ,             \tag{3}
\]
where \(J_s\) is the same-loop contribution of loops of length
less than \(20h\) meeting the closed disk. All relevant curves
are locally finite by the [local graph description](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#the-local-graph-and-its-three-faces).

### The missing half-lines and the cross terms

For each curve counted in \(P_0\), take ordered pairs displaced
by arclength \(hz,\ |z|\le10\), with at least one endpoint in
the disk. The selection is symmetric. Both points \(x,y\)
have norm at most 12. After changing the second arclength to
\(z\), the same-tag kernel in \(J\), per first arclength and
\(dz\), equals
\[
 f\sqrt{\phi_2(x)\phi_2(y)}
 \exp\left(-\frac{r|x-y|^2}{2h^2}
 -\frac{(1-r)^2(|x|^2+|y|^2)}{4h^2}\right).
\]
Thus it is at least
\((1-4000h^2)\phi(z)(\phi_2(x)+\phi_2(y))/2\).
Indeed the ratio of arithmetic to geometric mean is a hyperbolic
cosine with argument of modulus at most \(60h\), and
\(\cosh u\le\exp(u^2/2)\). By symmetry keep the first density
and restrict the first point to the disk.
The normal tail beyond ten costs at most \(2\phi(10)/10\)
in the row. At each arm start the missing part costs at most
\(hf^2\int_0^\infty\bar\Phi(s)\,ds=hf^3\), since the
density is at most \(f^2\). The three losses total less than
\(.191h\). Loops of length \(20h\) or more have no such loss.

Keep also all six ordered pairs of distinct arms at arclengths
\(hs,ht\) with \(s,t\ge0,\ s+t\le10\). The distance is
at most \(h(s+t)\) and both norms are at most .141 by MR2.
Using the factor \(1/4\) relative to equal tags, they contribute
at least
\[
 \frac64 hf^3\exp(-.141^2/(1+r))
       \int_0^{10}u\exp(-u^2/2)\,du>.094h .
\]
Together with (2) these disjoint terms prove (3), using
\(h\ge9.99\cdot10^{-14}\) for the fixed normal tail.

### Small loops and the improved regret

Fill the outermost short loops meeting the closed disk with
their respective exterior labels and use a constant label
outside the disk. A short loop surrounding part of the disk
must meet it, since the loop cannot surround the whole disk.
Write \(B\) for the result. No new interior perimeter is created, so
\(P(B)\le P_0+11\exp(-60.5)\).
For a short loop of length \(\ell\), integrate neighbors up to
\(\min(h,\ell/2)\) in both directions. The row per Gaussian
length is at least \(.2\min(2,\ell/h)\) by the conditional
density bound of [AA1](THREE_CELL_ARM_ALIGNMENT.md#a-local-bound-on-orientation-error).
The area of the fill is at most \(\ell^2/(4\pi)\), and its
maximum density is at most 1.01 times the minimum on the loop.
Thus its Gaussian mass is at most \(5h\) times the loop
contribution to \(J_s\). In (1) we may use
\[
 P(B)-P_*\le .023h-J_s,\qquad
 D\le5hJ_s+\exp(-60.5)<4h,\qquad
 D_1\le60hJ_s+.001h .
\]
Here \(J_s\le J<.6\). The negative term \(-600J_s\) absorbs
the part of the linear moment error proportional to \(J_s\).
It follows that \(\delta_A\le14h\), and the balanced polar
estimate gives \(L(A)\le17h\).

### Applying the signed comparison

In this improved frame \(L(A)\le1.7\cdot10^{-8}\), so all
the depth bounds and pure directions of SE2 apply at
\(e\le10^{-9}\). For the orientation estimate (1) of AA1
use (3) directly. With its cutoff \(\chi\), the length of
the retained curves weighted by \(\chi\) is at most \(P_0\).
The absolute flux of the short loops is at most \(J_s\)
by the same cancellation as in AA1, since \(14\ell\le
.2\min(2,\ell/h)\). Hence the orientation error on the
retained curves is at most
\[
            L(A)+.023h+10^{-19}<5.2\cdot10^{-8}.
\]
This replaces the width-dependent row bound at the start of AA1.
In the [transverse slices](THREE_CELL_ARM_ALIGNMENT.md#transverse-slices-determine-the-offset)
use the .22 area bound starting at radius \(10^{-4}\)
instead of \(10^{-5}\), since \(10^5e\le10^{-4}\). Replacing
\(10^{-15}\) by \(10^{-12}\) in that depth test still suffices.
All remaining slice bounds are identical, so the vertex has
norm below .00162. The signed comparison there uses \(h\le
10^{-8}\) in SE (4) and \(.32(.028+h^2/(2\cdot10^{-13}))<.009\)
for the marginal correction, both valid here. Smaller displacements
are covered by UA1. The same positive remainder contradicts the
derivative inequality for every nonsimplex. This proves MR3.

## A necessary sum over trivalent junctions at larger angles

**MR4.** Let \(10^{-13}\le\theta\le10^{-8}\), retaining maximality
and \(S'_r(A)\le S'_r(T)\). Count genuine junctions of the actual
jump graph in the closed disk of radius 11.1. At a four-valent
contact continue each pair tag through the contact. At a trivalent
junction \(p\) let \(\ell_{pi}\) be the length of the path of tag
\(i\) to its next trivalent endpoint, with infinity allowed. Define
\[
 Z=\frac13\sum_{p\ {\rm trivalent},\ |p|\le11.1}
     \exp(-|p|^2/2)\sum_{i=1}^3\min(1,\ell_{pi}/(2fh)).
\]
Then the following hold.

* With \(W_A\le W_T\), every nonsimplex maximizer requires
  \[
                   Z>.38+3\cdot10^{-8}/h .                      \tag{4}
  \]
  In particular at least four genuine trivalent junctions are
  needed throughout the added band. Arbitrarily many four-valent
  contacts are allowed in this test.
* Without a hypothesis on \(W_A\), at most one **genuine**
  junction of either valence in this disk suffices for rigidity.

### A bound before knowing the topology

Use the local graph description above and the
[continuation by tag at four-valent contacts](THREE_CELL_TRIVALENT_PASSAGES.md#contacts-and-the-remaining-obstruction).
The two tangent graphs preserve the ordered labels on their
sides. Cut at a generic radius in \((11.5,12)\). Inside the
cut, continuation gives fixed-tag paths and cycles, with
intersections between different tags only at the contacts.
A single path of a given tag cannot cross itself there since
there are just two germs of that tag. In particular a cycle
is Jordan, and its exterior label along the open arcs is
constant. Nested short cycles can be filled from the outside
as before. Distinct nonnested fills have disjoint interiors,
since no crossings occur. Contact points have zero length,
so there is no perimeter cost at those points. Equivalently
one can separate the two graphs in small disks and pass to
the limit in the fills as in the cited argument.

Use \(P_0,J_s\) as in (3) on this decomposed drawing, retaining
all open paths no matter how short. In the symmetric row
calculation the missing integral at an end of such a path
is bounded by the integral of \(\bar\Phi(s/h)\) from zero to
the path length, with Gaussian length density and with \(s\)
restricted to \(s\le10h\). Only ends within radius 11.1 can
matter, so artificial ends cost zero. At each contributing end
the density along that stretch is at most
\(f^2\exp(-|p|^2/2)(1+121h)\). The unweighted integral is
at most both \(hf\) and \(\ell_{pi}/2\). Thus the total debit
is bounded by \(3f^3(1+121h)hZ<.191hZ\) when \(Z>0\), and
vanishes otherwise.

Set \(\lambda=4000h^2+2\phi(10)/10\le.000041h\).
By (2), dropping all other interactions,
\[
 (1-\lambda)P_0+J_s\le P_*-.075h+.191hZ .                    \tag{5}
\]
Assume \(hZ\le .38h+3\cdot10^{-8}\).
After the same short fills and exterior cutoff as in MR3,
\(P(B)-P_*\le5.74\cdot10^{-9}-J_s\).
Hence (1) gives \(\delta_A\le3.45\cdot10^{-6}\)
using \(D<4h,\ D_1\le60hJ_s+.001h\).
The polar estimate applies and gives \(L\le4.2\cdot10^{-6}\).
The depth table and its proof use just this bound and
\(e\le10^{-8}\), including the deletion of the first \(5000e\).

With the two-step hypothesis, RT2 now gives the full conclusion
of MR2. Without that hypothesis suppose there is at most one
genuine junction in the disk. If there is no trivalent junction,
(5) gives \(P(B)-P_*\le-.074h-J_s\), contradicting
\(\delta_A\ge0\) in (1). There is therefore one trivalent
junction. The depth table, pure directions and wedge argument
did not use the two-step hypothesis before invoking RT2.
They exclude even adjusted triple ties at every radius at
least .14, since the omitted posterior there is below .283
and prices have span below \(.285h\). Thus there is exactly
one genuine junction globally. Its three distinct tags cannot
return to it, and local finiteness makes the arms proper.
In this branch a trivalent cusp is allowed. Only the graph and
the side labels are used from here on.

### Cancellation at a single junction

Let \(p\) be that junction in either case and put
\(a=\exp(-|p|^2/2)\). The missing starts cost at most
\(3f^3(1+121h)ha\). Denote by \(C_*\) the contribution of
distinct arms to the normalized simplex interaction. By D1–D3,
\[
 N_T'(\theta)/(2f)=P_*-3f^3\theta+C_*,\qquad 0<C_*<.116h .
\]
Keep all six ordered cross terms with arclengths \(hs,ht\)
on the entire quadrant. Centering the actual curves at \(p\),
[OA4–OA5](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#a-pointwise-arclength-comparison)
bound the sum of these kernels from below by the corresponding
reference sum, pointwise in \(s,t\). This only uses unit speed
and common starting point. Restoring \(p\) multiplies each
kernel by at least
\[
 \exp\left(-\frac{|p|^2+h(s+t)|p|}{1+r}\right).
\]
In the reference integral put \(u=s+t,\ v=s/u\).
At fixed \(v\) the density in \(u\) is proportional to
\(u\exp(-cu^2/2)\) with
\(c=v^2+(1-v)^2+rv(1-v)\ge1/2\). Thus the mean of \(u\)
is at most \(\sqrt\pi\). By Jensen the integrated factor
is at least
\[
 a\exp\left(-\frac{h^2|p|^2}{2(1+r)^2}
             -\frac{\sqrt\pi h|p|}{1+r}\right)\ge a(1-121h).
\]
This also gives the weaker bound with 10 in place of
\(\sqrt\pi\) used in subsequent comparisons. The full
quadrant avoids any tail at \(s+t=10\), which would differ
from a radial cutoff of ten. Allowing the spare \(10^{-21}h\)
below, we have
\[
 (1-\lambda)P_0+J_s
 \le P_* -3f^3\theta + C_* + 3f^3(1+121h)ha
               -a(1-121h)C_*+10^{-21}h .
\]
The first-order contribution is nonpositive because
\(\theta\ge h\) and \((1-a)(C_*-3f^3h)\le0\).
It follows that \(P_0+J_s\le P_*+.000026h\).
Repeating (1) yields \(\delta_A\le.022h,\ L\le.027h\).

Apply the last step of MR3. SE (3) and its pure directions
follow from SE1 and the improved regret alone, and the arms
are already available. The orientation error is below
\((.027+.000027)h+10^{-19}\). Use \(10^{-3}\) for the initial
slice-test radius, replacing the cubic subtraction by \(10^{-9}\).
In the signed comparison of AA1 retain the coefficient
\(1.004(.020)+.004(.87)<.024\) on the displacement in the
bound for \(|I+3p/4|\). Then
\(.32(.024+h^2/(2\cdot10^{-13}))<.009\), so SE (6) still
holds. The same contradiction proves both assertions of MR4.

## Bounding the junction sum without separation

**MR5.** Under maximality and \(W_A\le W_T\), the sum \(Z\)
in MR4 is below 27.5 for \(h\le.008\), and below 25.35 for
\(h\le10^{-8}\). The derivative assumption is unnecessary here.
At \(\theta\le1.2\cdot10^{-9}\) the right side of (4) is at
least 25.38. This gives the exclusion and the doubled-angle consequence
stated in the results section.

We charge the first part of each incident path to the conditional
slack, using a local length estimate to prevent multiple charging.
Write \(\Sigma\) for the jump interfaces in \(B_{12}\). For every
receiver \(y\),
\[
 \int_\Sigma \exp(-|x-y|^2/h^2)\,d\mathcal H^1(x)
       \le 4\pi f h \exp(144h^2/4).                              \tag{6}
\]
To see this, use the [reciprocal-gradient test of KC1](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md#exact-stability-bound-and-curvature-lower-bound)
on all tags. More explicitly write \(a_i\) for the norm of the
score-contrast gradient on tag \(i\), and
\[
 d\omega=(2\pi a_i)^{-1}
           \exp(-(1-r)|x|^2/(2(1+r)))\,d\mathcal H^1(x).
\]
In the test of KC1 multiply the speed by
\(g(x)=\exp(-r|x-y|^2/(2h^2))\) and by each component in
turn of the corresponding unit vector from OA2.
Adding [the two stability tests G1](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds)
gives
\[
 M:=\int_\Sigma g^2\,d\omega \ \ge\
 \frac r{h^2}\iint_{\Sigma^2} c_{ij}g(x)g(x')
        \exp(-r|x-x'|^2/(2h^2))\,d\omega(x)d\omega(x'),
\]
where \(c_{ii}=2,\ c_{ij}=1/2\) otherwise. Truncation on the
regular pieces is justified as in KC1. Factor the exponential
into \(g(x)g(x')\) times
\(\exp(r(x-y)\cdot(x'-y)/h^2)\). Each term of its series gives
a nonnegative quadratic form since \(c\) is positive semidefinite
and the powers of the dot product are Gram kernels. The constant
term contributes at least \(M^2\) before the prefactor, since
\(c=\frac32 I+\frac12{\bf1}{\bf1}^{\mathsf T}\).
The series converges uniformly for fixed \(h,y\) on this disk.
Thus \(M\le h^2/r\). Now \(a_i\le 2rf/h\) and
\((1-r)/(2(1+r))=h^2/(2(1+r)^2)\le h^2/4\), giving (6).

Write \(w(y)\) for the conditional two-step slack and
\(F_i=T_r1_{A_i}\). Use \((a,b)=(.328,.410)\) in the larger
range and \((.333332,.417)\) in the smaller. For each vertex
in the sum, \(1-2\max_i F_i(p)\ge a\) by the centered price
span below \(.30h\) from PRJ2. On \(y=p+ht u\) for uniform
unit \(u\) and \(0\le t\le b\),
\[
 w(y)\ge 1-2\max_iF_i(y)\ge a-.79789t>0,\qquad
 \mathbb E_u w(y)\ge a-.572t-.484t^2.                          \tag{7}
\]
The first bound uses [TS1](THREE_CELL_TWO_SCALE_EXCESS.md#the-score-region-without-a-majority)
and \(h|\nabla F_i|\le f\).
For the second, the three \(h\nabla F_i(p)\) are \(r\) times
the conditional centroid columns. The sum of their squared norms
is at most \(P_*^2\) by RR13. The mean support of their triangle
is its perimeter divided by \(2\pi\), at most \(3P_* /(2\pi)\).
Also \(h^2|\partial_{uu}F_i|\le 2\phi(1)\) by integrating the
positive part of \(Z_1^2-1\) for standard normal \(Z_1\).
Taylor's inequality now yields (7).

Multiply (6) by \(w(y)\) and integrate in \(d\gamma_2(y)\).
For a lower bound take the first \(\min(fh,\ell_{pi}/2)\)
of each counted incidence. They lie in \(\Sigma\), and these
segments are disjoint up to length zero, even when both ends
of one path are counted. Fix one point \(x\) of such a segment
and set \(s=|x-p|/h\le f\). In the \(y\) integral keep
\(t\le b\). The kernel factor is
\(\exp(-s^2-t^2)\exp(2st\cos\alpha)\) with \(\alpha\) the
angle to \(x-p\). For the constant lower bound \(a-.79789t\)
the angular mean of the last exponential is at least one.
For the nonnegative remainder use \(1-.8t\) pointwise.
By (7) the resulting integrated lower bound is
\[
 h^2\exp(-|p|^2/2-11.1hb-h^2b^2/2)\exp(-s^2)\,I,
\quad
 I=\int_0^b t(1-t^2)
  [a-.79789t+(1-.8t)(.79789-.572-.484t)t]\,dt .
\]
Here the Gaussian density is bounded from below before angular
averaging. Along each retained segment the mean of
\(\exp(-s^2)\) is at least \(1-f^2/3\) since the distance
is bounded by arclength from its start. The lengths weighted
by \(\exp(-|p|^2/2)\) sum to \(3fhZ\). Using RR12 on the
upper bound gives
\[
 Z\le\frac{4\pi\cdot.0601}{3r^2(1-f^2/3)I}
            \exp(144h^2/4+11.1hb+h^2b^2/2).
\]
The two evaluations give the stated bounds. The remaining
obligation at \(1.2\cdot10^{-9}<\theta\le10^{-8}\) is to
exclude the overlap of this estimate and (4), or bypass the
count by a different rigidity argument.

The [directed scalar checks](check_three_cell_ratio_regret.py)
use python-flint with 176-bit Arb arithmetic and assertions enabled.
Run them together with the linked RR, SE and AA checks for
unchanged estimates. They certify scalar inequalities only.
