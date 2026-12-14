# Conditional means of the three interface normals

For three planar cells of arbitrary masses let \(P\) count Gaussian
interface length once, \(C_i=\int_{A_i}x\,d\gamma_2\),
\(W=\sum|C_i|^2\), \(q=\|(\gamma_2(A_i)-1/3)_i\|_2\) and
\(P_*=3/(2\sqrt{2\pi})\). Write \(T\) for the centered regular tripod.

**CN1.** For every measurable three-cell partition of the Gaussian plane,
\[
       P_*^2-W\ \le\ \frac{200}{11}\left(P-P_*+12q^2\right).      \tag{1}
\]
Equality requires \(T\) up to symmetries and null sets. The key is
that the errors of the two translation corrections in
[CPV1](THREE_CELL_CENTROID_PENALTY.md) have the same integral on
each of the three interface types. Retaining those means controls
the anisotropy of the correcting matrix.

**CN2.** Let \(A\) be an ordinary balanced planar maximizer at
\(r=\cos\theta\), \(0<\theta\le u=.00004\), \(h=\sin\theta\).
For \(N_A(t)=1-S_{\cos t}(A)\) assume at fixed partitions
\[
  2N_A(\theta)-N_A(2\theta)\le 2N_T(\theta)-N_T(2\theta),
  \qquad S'_r(A)\le S'_r(T).                                   \tag{C}
\]
Then \(A=T\) up to symmetries and null sets. No hypothesis on
junctions or connectivity is needed. Consequently every nonsimplex
[RR8 minimum-ratio witness](THREE_CELL_RANK_ROUNDING.md) satisfies
\[
                .00004<\theta<\arccos(.90264).
\]
For \(0<t\le u\), a failure of optimality or uniqueness in
\((0,t]\) forces a strict value failure in \((t,2t]\).

## Variational reduction for CN1

Minimize \(P+aW/2+12q^2\) with \(a=.11\) and write
\(\delta=P_*^2-W,\ p=P_*+aP_*^2/2\). We use the proof of CPV1
through its equation (10), detailing the parameter changes.
The support bound gives \(\delta\ge0\), and comparison to \(T\)
gives \(P+12q^2\le P_*+a\delta/2\le p\).
The initial binary isoperimetric estimate gives
\[
 q^2\le(p-1.5(.3635))/(12-1.25)<1/144 .
\]
Thus CPV (3), using [Milman–Neeman, Theorem 1.1](https://arxiv.org/abs/1805.10961)
at the prescribed masses, gives
\(P\ge P_*-3q^2,\ 18q^2\le a\delta\). All masses are in
\((.29,.38)\), with \(I''\ge-4\) there for the Gaussian profile \(I\).

The compactness, local almost minimality, planar regularity
([Cicalese–Leonardi–Maggi, Theorem 5.2](https://arxiv.org/pdf/1409.6652))
and variations of CPV (4)–(8) apply with the same mass multiplier
24. In particular every directional second moment of perimeter
is bounded by \(K=P+24(.685)q+1.6a\), using the actual perimeter
in the first term of CPV (5). We have \(2aK<1\). Parallel strips
are excluded by the same interval argument since
\(I(.24)+I(.38)>p\). This gives full translation rank.

Use cyclic orientations, with unit label vectors \(\alpha_i\)
in the label plane spaced by \(120^\circ\), one for each pair.
Denote by \(n\) the corresponding physical unit normal and by
brackets the probability average over Gaussian perimeter.
Use the matrices and translation errors of CPV1
\[
 L=\langle\alpha\alpha^\top\rangle,\quad M=\langle n\alpha^\top\rangle,
 \quad A_0=M L^{-1},\quad g=\alpha-A_0^{-1}n,\quad G=\langle |g|^2\rangle .
\]
Both matrices \(L,M\) are invertible. Let \(B(z)\) be the symmetric
traceless matrix with first row \(z^\top\). Write
\[
 L=(I+B(l))/2,\quad d=|l|,\quad I-A_0^\top A_0=sI+B(v),
 \qquad R=2(\|L\|_F^2-\|M\|_F^2).
\]
By the summed second variation CPV (9) and the mass bound,
\[
 \begin{split}
 G&\le F R,\qquad F=aP/(1-2aK)<.105,\\
 R&=1+d^2-W/P^2\ge d^2+
       [1-3(P_*+p)a/18]\,\delta/P^2.                           \tag{2}
 \end{split}
\]
To see \(d<.25\), use the three cell perimeter bounds from
CPV1 with \(.432\sqrt{3/2}<.53\), giving
\(Pd\le 2P-3(.3635)+4q^2+.53q\).
Moving \(.25P\) to the right first leaves
\(1.75p-3(.3635)+.53^2/68<0\) as an upper bound on
\((d-.25)P\), using \(P\le p-12q^2\) and completing the square.
The same calculation with \(d\) itself now gives
\[
       d\,m\le 2m-3(.3635)+.53^2/68,\qquad m=P_*+a\delta/2,       \tag{3}
\]
since \(12(2-d)-4\ge17\).

## The constraint on the three means

Put \(B_0=A_0^\top A_0\), \(H=\|B_0\|_{\rm op}\),
\(N=\langle g^\top B_0g\rangle\).
Expansion using \(\langle g\alpha^\top\rangle=0\) gives
\[
 N=s+l\cdot v\le HG,\qquad
 R=(1+d^2)N+(1-d^2)l\cdot v,\qquad
 H=1-N+l\cdot v+|v| .                                          \tag{4}
\]
In particular
\[
 H\le\min\left(\frac2{1-d},
            \frac{2(1+d^2-R)}{(1-d)^2}\right)
\]
by \(\operatorname{tr}(B_0 L)=1-N\) and \(A_0=ML^{-1}\).
Suppose \(R>0\). Then \(l\cdot v>0\) by (2), (4) and \(d<.25\).

For tag \(i\) let \(e_i\) be the double-angle vector of \(\alpha_i\).
There is a fixed orthogonal map \(O\) with \(e_i=O\alpha_i\)
on the three tags. Their perimeter probabilities are \(t_i/3\)
where \(t_i=1+2l\cdot e_i>0\), by the tight frame identity.
Since the only linear dependence of the \(\alpha_i\) is their
sum, orthogonality of \(g\) to \(\alpha\) implies
\[
         \mathbb E[g\mid i]=b/t_i,\qquad b=\langle g\rangle .
\]
Put \(D=\sum_i 1/(3t_i)\). We will use
\[
 D\ge 1+\frac{2d^2}{1+d},\qquad
 \left|\sum_i e_i/(3t_i)\right|\le \frac d{1-d}D .              \tag{5}
\]
Indeed \(D=(1-d^2)/\prod_i t_i\), with product at most
\(1-3d^2+2d^3\) by the triple-angle identity. For the second
bound identify \(e_i\) with the cube roots of unity and \(l\)
with a complex number in the same coordinates. Multiplying the
vector sum by the product gives \(-l+\bar l^2\), by expansion.

Use \(|n|=1\) in \(n=A_0(\alpha-g)\). Multiply by \(e\) and
average to obtain
\[
 Nl+\operatorname{Cov}(e)v
       =-OB_0 b+\langle e\,g^\top B_0g\rangle .                \tag{6}
\]
Here \(1-\alpha^\top B_0\alpha=s+e\cdot v\) and
\(2\langle e\alpha^\top B_0g\rangle=OB_0 b\).
The smallest eigenvalue of \(\langle ee^\top\rangle\)
is \((1-d)/2\) by the same double-angle calculation as CPV1.
Taking the scalar product with \(v/|v|\) thus bounds the left
side below by \(c|v|\), \(c=(1-d)/2-d^2\).

Split \(g\) on each tag into its conditional mean and its
centered part. The latter has total squared norm \(G-D|b|^2\).
The mixed terms in (6) vanish. By (5), with \(\eta=d/(1-d)\),
\[
 c|v|\le H\big[|b|+\eta D|b|^2+G-D|b|^2\big]
           \le H\big[\sqrt{G/D}+\eta G\big].                   \tag{7}
\]
The bracket increases up to \(\sqrt{G/D}\) since
\(2\sqrt{DG}<1\), using \(D\le1/(1-2d)\), (2) and
\(R\le1+d^2\). This retains cancellation between the three
means even when the conditional variances are unequal.

## Two scalar variables suffice

Put \(t=\sqrt R\) and
\[
 J=\frac{\sqrt{F/(1+2d^2/(1+d))}+tF\eta}{c}.
\]
Then \(|v|\le HtJ\) and \(H\le1+(1+d)HtJ\). By (4) we need
\[
             1\le (1+d^2)HF+(1-d^2)(d/t)HJ.                   \tag{8}
\]
The checker bounds the right side strictly below .98.
It starts with \(0<t\le1.04,\ 0\le d\le\min(t,.25)\).
On a box use (2) to upper bound \(\delta\) by
\(\min(P_*^2,p^2(t^2-d^2)/(1-3(P_*+p)a/18))\), hence upper
bound \(m,q,K,F\). Discard violations of (3). Use both initial
bounds on \(H\), also \(1/(1-(1+d)tJ)\) when the denominator
is positive. Upper bound \(d/t\) by one on boxes touching zero.
Bisect both intervals if needed. This contradicts (8), leaving
\(R=0\). Equation (2) gives \(\delta=0\), so the support equality
case in CPV1 forces the minimizer to be \(T\). Comparing arbitrary
partitions to this minimum proves (1), including equality.

## Application to the junction

We extend [WD1–WD2](THREE_CELL_NESTED_WINNER_DISKS.md) over
\(.0000235\le\theta\le u\). Put \(e=2\sin(\theta/2)\le u\),
\(f=1/\sqrt{2\pi}\), \(\rho(x)=f^2 e^{-|x|^2/2}\).
Here \(L(A)\) denotes linear regret in the polar frame of
[MR1](THREE_CELL_RATIO_REGRET.md). As in WD1 clip at a generic
radius in \((10.99,11)\) and call the result \(B\).
[PF1](THREE_CELL_PRINCIPAL_FACES.md) excludes short binary
cycles on the whole band. We give the changes required in WD1.

### Entering the disk tests

Use [GP (5)–(7)](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md) with
\((U,a,b)=(u,.33331,.417)\) for the path calculation. The
half-path and short-path tests with the auxiliary factor 1.002
give 37. Use \(1.005>e^{111u}\) instead, so the coefficient
is below 37.12. The two-label row of
[NI1](THREE_CELL_NETWORK_INTERACTIONS.md) still works with
\(z=.431,c=.045\). The WD1 perimeter calculation gives
\[
 P(B)<P_*+1.761h,\qquad
 \delta_A=P_*^2-W_1(A)<32.1h.
\]
Indeed the excess before clipping divided by \(h\) is at most
\[
 \frac{P_*\ell-.075+2f(.0601)(37.12)e^{36u^2}/(1-u^2)^2}
      {1-u\ell}<1.76,\qquad \ell=1900u+10^{-20}/.0000174.
\]
The changed mass and absolute first moment are at most
\(e^{-60},12e^{-60}\). In (1) use \(q_B^2\le2e^{-120}\)
and absolute first-weight change at most \(1.7(12)e^{-60}\)
as in CPV (13). This proves the deficit bound.

The WD1 integrated Hessian calculation now gives
\(L(A)\le1.21\delta_A\) and least centroid singular value
above .39. Thus \(L(B)\) and the orientation error
\(P(B)-P_*+L(B)\) are below the same \(\epsilon=.00172\)
as in WD1. The directional and radial perimeter second moments
remain below 2.04 and 3.05. In the
[DF1](THREE_CELL_DIRECTIONAL_FLUX.md) price calculation of
WD1 take \(\tau=.012\) and replace the quadratic coefficient
.54 by .56 since \(e^{9\tau}/2<.56\). With the same retained
levels, cutoff and tail, this gives price span less than \(.069h\).

### Starting the density integration earlier

We need the mass formula of WD1 without increasing its subtraction
.0084 at the larger noise. In the radial cuts of
[SE1](THREE_CELL_SECTOR_ESCAPE.md) use the improved outward
displacement estimate starting at radius 80 in noise units.
For \(|x|\ge70,\ |z|\le10\) write \(z_n,z_t\) along and across
\(x\). Then
\[
 (|x+z|-|x|)_+\le (z_n)_++z_t^2/120
\]
by subtracting \(|x|+z_n\ge60\) from the square root.
For \(|x|<70\) a crossing requires \(|z|\ge10\).
The conditional exponential allowance in the MR2 integration
is \(\exp(.0005+.0003|z|)\) above, and \(e^{-.0005}\)
below through norm five, by the density ratio in MR2
(\(|x_0|\le3,\ b\le.2\)). Thus the mean outward cost is below
\[
 e^{.0005}(f+1/120+.0015+.00001)<.411 .
\]
Indeed the exponential correction with the crude displacement
\(|z|\) costs at most \(.0003\sqrt{24}\) by SE1, and the
tail beyond ten costs at most
\((\sqrt{24}e^{-50})^{1/2}\) by Cauchy–Schwarz.
These estimates also suffice for SE1 with its smaller tilt.

In SE (2) start at 80 with \(D=.84\). For the two rows below
the resulting \(k\) satisfies \(k(n-80)>20\), hence the area
at \(n\) exceeds 100. Restart there with \(D=1.36\). The last
column bounds \([k(1-nu/b)/2]^2\) below for this second \(k\).

| Center radius at most | \(b\) | Lower density factor | Upper factor | \(n\) | Area coefficient |
|---:|---:|---:|---:|---:|---:|
| 3.61 | .055 | .81 | 1.23 | 145 | .066 |
| .6 | .017 | .989 | 1.011 | 125 | .12 |

Only the disk through \(ne\) is needed for the start.
Thus for all WD1 tests with \(b\ge.01\), MR2 can start
at \(145e\). Its loss satisfies
\(1.36(145u+.0005(.2))<.0084\).
The mass formula, first successful slice argument and joint
depth and density bound WD (2)–(4) apply unchanged. This
excludes the opposite winner on all the enlarged wedges
from radius .329 through 1.2.

### Propagating the sectors

In the axial cap of [SPK2](THREE_CELL_SLACK_PACKING.md)
keep the start \((1.05,.72)\) and the 120 arcs of WD1.
Use curvature \(k=p\cdot n-.207\) at each start.
The upper tip is in \((2.048,2.049)\times(.030,.031)\).
The two-rival disk tests pass on all 121 covering rectangles.
The support exceeds curvature by more than .205 on all pieces
by the endpoint test. On arclength .005 either way the turn
is at most .010, and \(2.2(.010+1-\cos^3(.010))<.023\).
Use \(K_p=p\cdot n-.182\) for the tangent graph. The collar
of radius .001 contains the test through \(|Z|\le10\).
In SPK (6) the mean bracket is at least \(.09-10h^2\).
Twice the surplus over one half is at least
\(.179fh-10000h^3-2e^{-50}>.069h\).
This suffices for the successive translations with step
\(.001h^2\).

The SPK2 removal by [ILC1](THREE_CELL_INTERNAL_CUT.md)
again has separation .09. The \(3h\) disks for receivers
outside \(B_{.33}\) start beyond .329 and change angle by
less than .001. The same omitted coordinate thus gives
absolute degree one at width \(\sqrt{8/5}h\) and excludes
all exterior triple ties. The checker repeats the SPK2
rank and packing estimates at \(u\), including
\(4/3+.4u<1.33335\) and the predictor shift. As in WD1,
at most two regular preimages and absolute degree one force
one preimage. Continuation in width and price gives a unique
regular adjusted tie in \(B_{.33}\) and three proper arms
of distinct tags. Additional binary components are allowed.

### The second use of CN1

In the second WD1 perimeter calculation take
\((|x|+10h)^2\le |x|^2+.010\) for \(|x|\le11\).
The two integrated same-curve coefficients sum to at most
.251 since \(1/(2(1+r)^2)<.1255\). Thus the debit is below
\(.251(3.05+.010(.6))h^2<.77h^2\), apart from the same
normal tail. The integrated missing starts and distinct-arm
terms still use \(1+.21h\) and \(1-1.66h\). This gives
\(P(B)-P_*<1.006h^2\) after clipping. Equation (1) yields
\(\delta_A<19h^2\), so MR1 gives \(L(A)<23h^2<4.21\cdot10^{-8}\).
The orientation integral with the [AA1](THREE_CELL_ARM_ALIGNMENT.md)
cutoff is below \(25h^2+10^{-19}<5.2\cdot10^{-8}\).

For the .024 depth exclusion, let \(b=.017,\ s=125u\).
At radius \(s\le t\le b\) the second row of the table gives
area at least \(.12 b^2((t-s)/(b-s))^2\), by the integrated
lower bound with the same \(k\) throughout. At depth .024
or more the regret is therefore at least
\[
 .12\rho(.617)b^2\big(.024-b+(b-s)/3\big)>23u^2
\]
by integrating the areas and keeping the base depth at \(b\).
The first row gives all three depth exclusions in SE (3).
The transverse slices AA (2)–(3) give displacement below
.00162 and directions within .0015 radians.

Use [UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md) through
displacement \(2\cdot10^{-13}\). Otherwise use .0019 in
the SE3 returns, where \(e^{12(.0019)+30u}<1.025\), and
.002 in the final diagonal estimate. Use the AA rotation and
centroid bounds of DF3 and the centered marginal correction
of CPV3 as in WD2. The checker verifies the corrected coefficients
\(56,135,685,.025,.085\), giving the strict contradiction of
SE (6). WD2 covers smaller angles. This proves CN2.
RR8 gives (C) at a minimum-ratio witness. The same maximum
gain argument as WD2 gives the doubling statement.

A value comparison on \((.00004,.00008]\) would now imply
unrestricted uniqueness through angle .00004. That comparison
remains open. The [unrestricted intervals](THREE_CELL_COVERAGE.md)
are unchanged.

## Replay

Run [check_three_cell_conditional_normals.py](check_three_cell_conditional_normals.py)
with assertions enabled in the repository Python environment.
It uses Arb, the WD strip and disk integrations and the earlier
scalar routines imported there. It checks bounds and subdivisions.
The variational argument, conditioning identity, geometric transfer
and signed comparison are analytic and require independent review.
