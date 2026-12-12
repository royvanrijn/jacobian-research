# Classification of planar fractional perimeter cones

**Theorem.** Fix $0<s<1$ and a finite label set. Among nonconstant
dilation-invariant measurable partitions of $\mathbb R^2$, the local
minimizers of the equal-weight fractional perimeter are, up to null sets,
rigid motion and relabelling, the two complementary half-planes and the
three sectors of opening $120^\circ$. Here local minimality means minimality
against every partition agreeing almost everywhere outside the comparison
ball, with no volume constraints. The one-phase partition has zero perimeter.

This gives the classification in Theorem 3.4 of Cesaroni and Novaga
throughout the range asked for in their Remark 3.5. The two candidate cones
already minimize in this range. The exclusion of other cones requires
allowing one label to occupy several sectors.
[Cesaroni–Novaga, arXiv:1910.03429v3](https://arxiv.org/pdf/1910.03429v3#page=9)

The competitor retreats a narrow sector along its bisector. A reference
partition extends its two neighbouring labels across the entire exterior.
After adding the two reflected face variations, the convexity of the radial
integral of the fractional kernel bounds the exterior discrepancy by its
stationary value. The retreat increases the evaluation radius, so the
discrepancy decays and the paired gain is strict. Tapering the retreat at
distance $L$ costs $O(L^{-s})$.

## 1. Reduction and stationarity

Write $K(z)=|z|^{-2-s}$ and use the ordered cut

$$
P(U;\Omega)=\iint_{(p,q)\notin\Omega^c\times\Omega^c}
     K(p-q)1_{\{U(p)\ne U(q)\}}\,dp\,dq.
$$

This is the sum of the relative phase perimeters in (1)–(2) of
Cesaroni and Novaga. A locally minimizing cone has finite cut in every ball
by comparison with a constant filling, whose cut is at most twice the
fractional perimeter of the ball.

**Reduction to finitely many sectors.** Take a ball of radius $2$ about the
vertex. With $m\ge3$ active labels, the finite-cut partition belongs to
$\mathscr A_m(B_2)$ in Gabard and Millot's notation. Set their order to
$s/2$ and $\sigma_{ij}=1$ for $i\ne j$. These coefficients are squared
distances of the vertices of a regular simplex with side length one, so
$\sigma\in\mathscr S_m^2$ and the tension ratio is $1<(m-1)/(m-2)$.
Their energy (1.19) is half the ordered cut, since the sum has a factor
$1/2$ and includes all three ways a pair can touch the ball. Thus the
comparison (1.26) follows from ball minimality. Theorem 1.4 gives a smooth
interface off a locally finite exceptional set. The phases have open
representatives, given by points with a neighbourhood on which the phase
is full almost everywhere (Corollary 5.6 and the following convention).
These representatives and their union of boundaries are dilation invariant
since the original partition is invariant up to null sets. A nonzero
interface point without a smooth neighbourhood would force a segment of
nonsmooth points on its ray inside $B_2$, contradicting local finiteness.
At each interface point on the unit circle the radial direction is tangent
to the smooth interface and transverse to the circle. The intersection
is therefore discrete and closed in the circle, hence finite. The labels
are constant on the open sectors between successive rays, and consecutive
sectors have different labels. [Gabard–Millot, arXiv:2506.20226v1, (1.19)–(1.21),
(1.26), Theorem 1.4 and Corollary 5.6](https://arxiv.org/pdf/2506.20226v1)

For two active labels the ordered cut is twice the fractional perimeter
of either phase. The planar two-phase theorem gives the half-plane for
every $s\in(0,1)$, including cones given initially only as measurable
partitions. [Savin–Valdinoci, arXiv:1202.0973v1, Theorem 1 and (1)](https://arxiv.org/pdf/1202.0973v1)

At a nonvertex point $p$ of a ray separating phases $i,j$, stationarity gives

$$
\operatorname{pv}\int K(p-q)(1_{E_j}(q)-1_{E_i}(q))\,dq=0. \tag{1}
$$

Near a nonvertex interface point the two labels occupy opposite half-disks. A compactly supported
smooth flow in a smaller disk differentiates the cut by change of variables. For the
smooth radial kernels $(|z|^2+\varepsilon^2)^{-1-s/2}$ the divergence theorem gives
the derivative as twice the integral of the displayed potential times outward normal
speed of $E_i$. The derivative integrand in the pulled-back double integral is
dominated by a constant times the original cut integrand on pairs touching a fixed
ball. This follows from the Lipschitz bound on the velocity difference and $|z||\nabla
K_\varepsilon(z)|\le(2+s)K(z)$. Thus the derivatives converge to the derivative for
$K$. On the ray, the local half-disks cancel exactly and the remaining potentials
converge locally uniformly. Arbitrary speeds of either sign give (1).

## 2. Retreat of a narrowest sector

Assume a finite-sector cone is locally minimizing. We will exclude every
cone with at least four sectors or three sectors with unequal angles.
Choose a narrowest sector $S$ of opening $2a<2\pi/3$. The same argument
excludes two unequal sectors by choosing the sector with $2a<\pi$,
whose neighbours coincide. Rotate coordinates so that $S=\{(x,y):g(x,y)=x-|y|\cot
a>0\}$. Its label is $A$, which can recur. Its upper and lower neighbours have labels
$B_+,B_-$, both different from $A$ but possibly equal to each other. Set

$$
e_1=(1,0),\quad v_\pm=(\cos a,\pm\sin a),\quad
S_t=S+te_1,\qquad p_\pm=te_1+r v_\pm,\qquad r>0,\quad t\ge0.
$$

In $S\setminus S_t$ use $B_+$ above the axis and $B_-$ below. Outside $S$ leave the
labels unchanged. Denote the resulting infinite comparison labelling by $U_t$. The
potentials of this labelling will give an identity for a bounded competitor. Write

$$
d_\pm(t,r)=\operatorname{pv}\int K(p_\pm-q)
   (1_{\{U_t(q)=B_\pm\}}-1_{\{U_t(q)=A\}})\,dq .
$$

Equation (1) gives $d_\pm(0,r)=0$. For the reference labelling $V_t$, use $A$ on $S_t$
and $B_\pm$ everywhere else according to the sign of $y$. This is a translate of
$V_0$. Its potential on either ray is $H r^{-s}$ with $H>0$. Indeed, reflection in the
upper boundary line exchanges $S_t$ with the angular interval $(a,3a)$ about the new
vertex. The reference upper neighbour contains that interval and more, since $3a<\pi$.
For coincident neighbours its angular length is $2\pi-2a>2a$ and it contains the
reflected sector as well. Half-disk cancellation makes the difference finite. The
lower ray is symmetric.

Only the original exterior $S^c$ contributes to the difference between $V_t$ and $U_t$. Put

$$
R=|p_\pm|=(r^2+t^2+2rt\cos a)^{1/2},\qquad
\arg p_\pm=\pm\theta,\quad 0\le\theta\le a .
$$

Define $D(\theta)$ to be the sum of the reference potentials minus the actual ones
contributed by this exterior, evaluated at the two unit vectors of arguments
$\pm\theta$. The exterior discrepancy is conical and independent of $t$. Consequently

$$
d_+(t,r)+d_-(t,r)=2H r^{-s}-R^{-s}D(\theta),\qquad D(a)=2H. \tag{2}
$$

Stationarity at $t=0$ gives the last identity.

## 3. The angular inequality

For $0<u<2\pi$ define the angular kernel

$$
k(u)=\int_0^\infty \frac{\rho\,d\rho}
                   {(1+\rho^2-2\rho\cos u)^{1+s/2}} .
$$

It is symmetric about $\pi$, strictly decreasing up to $\pi$ and strictly convex on
$(0,2\pi)$. Decrease follows from the integrand. For $\pi/2\le u\le\pi$, two
differentiations of the integrand give a positive term proportional to $-\cos u$ and
another proportional to $\sin^2 u$, with positive sum. For $0<u<\pi/2$, substitute
$\rho-\cos u=\sin u\cot v$ to obtain

$$
k(u)=1/s+f(u)I(u),\qquad f(u)=\cos u\,\sin^{-1-s}u,
\qquad I(u)=\int_u^\pi\sin^s v\,dv .
$$

Here $f''>0$, as is seen by differentiating
$f'=-\sin^{-s}u-(1+s)\cos^2u\,\sin^{-2-s}u$. Moreover $2f'I'+f I''=2+(2+s)\cot^2 u>0$.
This proves convexity. All differentiations under the integral are local away from
angles $0,2\pi$.

An upper exterior ray has angle $\phi\in(a,\pi)$. At the two evaluation directions its
radial integrals are $U=k(\phi-\theta)$ and $V=k(\phi+\theta)$. The contribution to
$D(\theta)$ per unit angle follows by subtracting the two label indicators on each
side.

| Actual label on the upper exterior ray | Distinct neighbours | Coincident neighbours |
|---|---:|---:|
| $B_+$ | $0$ | $0$ |
| $B_-$ distinct from $B_+$ | $U-V$ | inapplicable |
| $A$ again | $2U+V$ | $2(U+V)$ |
| Any remaining label | $U$ | $U+V$ |

When the upper exterior has label $A$ and the neighbours differ, the
upper reference indicator difference is $1$ and the actual difference
is $-1$. On the lower face the respective differences are $0$ and $-1$.
This gives $2U+V$. Lower rays give the same table with upper and lower
interchanged and $\phi$ their unsigned angle. The discrepancy vanishes
on both neighbouring angular arcs next to the faces. Its support
therefore stays at a positive angular distance from both moving
directions for all $0\le\theta\le a$.

Every entry is nondecreasing for $0\le\theta\le a$. This holds for $U$ by decrease of
$k$ on $(0,\pi)$. For $U+V$ its derivative is $k'(\phi+\theta)-k'(\phi-\theta)\ge0$.
For $U-V$ use

$$
-k'(\phi-\theta)-k'(\phi+\theta)
= k'(2\pi-\phi-\theta)-k'(\phi-\theta)\ge0
$$

since $\phi\le\pi$ and $k'$ is increasing. Finally $2U+V=U+(U+V)$. Integration gives
$D(\theta)\le D(a)$. Substituting in (2) yields the strict **paired gain**

$$
d_+(t,r)+d_-(t,r)\ \ge\ 2H(r^{-s}-R^{-s})>0
                \quad(t,r>0). \tag{3}
$$

## 4. A bounded competitor and its error

For bounded measurable $D\subset S$ relabel only $D$ by $B(p)=B_{\operatorname{sgn}
y_p}$, giving $U_D$. Use $m_p(E)=\int_E K(p-q)\,dq$. For $p\in S$, set $t=g(p)$ and
$d(p)=d_\pm(t,|y_p|/\sin a)$. Write $\chi(p,q)=1_{\{B(p)\ne B(q)\}}$ inside $S$. Let

$$
I_D=\{(p,q):p\in S\setminus D,\ q\in D,\ g(p)<g(q)\}.
$$

With both cuts taken in a ball containing $D$, the exact difference is

$$
P(U_D)-P(U_0)=-2\int_D d(p)\,dp+
4\iint_{I_D} K(p-q)(1-\chi(p,q)/2)\,dp\,dq . \tag{4}
$$

To verify (4), first truncate at $|p-q|>\varepsilon$. Put $A'=E_A\setminus S$. Pairs with one changed label contribute

$$
2\int_D [m_p(S\setminus D)+m_p(A')-m_p(E_{B(p)})]\,dp .
$$

Pairs with two changes contribute $\iint_{D^2}K\chi$. In $d(p)$ the positive set is $E_{B(p)}$ together with the lower
levels of $S$ having the same replacement label as $p$. The negative
set is $A'$ together with the higher levels of $S$. Thus adding
$2\int_Dd$ cancels both exterior terms, including the repeated copies in
$A'$. For a pair with lower level $p$ and higher level $q$, if only $q$
changes label the surviving coefficient is $2+2(1-\chi(p,q))$. If only
$p$ changes label the two contributions cancel. If both change, the
two ordered terms of $2\int_Dd$ sum to $2(1-\chi(p,q))-2$, cancelling
the two cut contributions $2\chi(p,q)$. Equal levels form a product-null
set since $g$ is affine with nonzero gradient on each side of the axis.
This proves (4) with truncated kernels.

To pass to the limit, reflection cancels the reference singularity uniformly in the
truncation, leaving a term bounded by $H r^{-s}$. Each exterior error is bounded in
absolute value by $C R^{-s}$ because the two actual neighbouring arcs have positive
lengths and discrepancies stay angularly separated from the moving directions. Since
$dp=\sin a\,dt\,dr$ on each side and $0<s<1$, these estimates justify dominated
convergence on bounded $D$. The nonnegative inversion integral and the separate cuts
converge monotonically. The original cut is finite. For general $D$, the identity
holds in the extended-real sense. The taper estimates below give a finite cut for the
competitor used in the proof.

Take $\eta(u)=\max(0,\min(1,2-u))$ and $D_L=\{p\in S:g(p)<\eta(|p|/L)\}$ for $L\ge2$.
The set is reflection symmetric, is contained in $B_{2L}$, and includes the two
patches $1/4<t,r<1/2$. By (3), pairing the two faces at the same $t,r$ gives
$\int_{D_L}d\ge c(a,s)>0$ independently of $L$.

The error in (4) is $O_{a,s}(L^{-s})$. On $I_{D_L}$, $|p|>L$, $|q|<2L$, and

$$
0<g(q)-g(p)\le |p-q|/L,\qquad 0\le g(p)-\eta(|p|/L)\le |p-q|/L .
$$

Both points have $0<g<1$, so lie in strips of bounded width. On opposite sides,
$|p-q|\ge |y_p|=r_p\sin a$ with $r_p>|p|-1>L-1$,
since $p=t_pe_1+r_pv_\pm$ with $0<t_p<1$. The available $q$ have area
$O(L)$. The bound for these pairs is
$O_{a,s}(L\int_{L-1}^\infty r_p^{-2-s}\,dr_p)=O_{a,s}(L^{-s})$. On the same side use
orthonormal coordinates $(u,n)$ along and normal to the ray, $n=g\sin a$. Let
$\delta=|u_p-u_q|$. Then $|n_p-n_q|\le |p-q|/L$ and $\delta\le |p-q|\le 2\delta$. At
fixed tangential coordinates the first normal coordinate ranges over length
$O(\min(1,\delta/L))$ since $g-\eta$ increases in $n$ at rate at least $1/\sin a-1/L$.
The second has the same length bound given the first. The $u_q$ interval has length
$O(L)$. Thus this contribution is at most

$$
C L\int_0^\infty \delta^{-2-s}\min(1,\delta/L)^2\,d\delta
=O_s(L^{-s}).
$$

For large $L$, (4) is strictly negative. This contradicts local minimality and
excludes every stated sector pattern, including $A,B,A,C$ and $A,B,C,A,B,C$.

## 5. The two minimizing cones

For the two half-planes, merge extra labels into one of the two existing
labels, an operation that can only decrease the cut. For a ball indicator
kernel and a binary indicator $u$, bound $|u(p)-u(q)|$ below by
$\operatorname{sgn}((p-q)\cdot\nu)(u(p)-u(q))$, where $\nu$ points into the
phase $\{u=1\}$ of the reference half-plane. The bound is exact for that
half-plane. Subtract the reference and integrate the signed comparison.
The resulting linear term vanishes by radial symmetry, since the indicator
change has bounded support. Integrating ball indicator kernels by the
layer-cake formula gives the fractional comparison.

For the tripod, [Theorems 1–2 and Corollary 3 of the general-kernel
junction note](NONLOCAL_JUNCTION_GENERAL_KERNELS.md#setting-and-statements)
give local minimality among labellings with any finite label set. That proof
rearranges parallel fibers via the one-dimensional Riesz inequality and
calibrates the resulting centered fibers by reflection. This supplies
sufficiency and completes the classification.

## Verification

The internal proof review checked the two-phase normalization, the
hypotheses of the planar regularity theorem, cancellation on a straight
interface, the angular table for both neighbour choices, and the
truncated energy identity and taper estimate. Independent mathematical
review remains pending. In particular, a review should reconstruct the
angular discrepancy and compare the two cut conventions in the
finite-sector reduction.

The [numerical diagnostic](check_planar_fractional_cones.py) from the
proof proposal runs from the repository root with

```sh
.venv/bin/python research/plurality-stability/check_planar_fractional_cones.py
```

The local replay with Python 3.12.3, SciPy 1.14.1 and NumPy 1.26.4
reproduced 77 angular-kernel quadrature comparisons with maximum relative
difference $1.52\times10^{-11}$ and 98,784 sampled angular table checks,
including duplicate entries. The stationary four- and six-sector
examples gave positive gains at $t=1/2$, $r=1$ for
$s\in\{0.1,0.25,0.5,0.75,0.9\}$. The proof uses the analytic inequalities
and the bounded competitor above.
