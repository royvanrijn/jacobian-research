# A planar Gaussian perimeter bound with a centroid penalty

For a measurable partition \(B\) of the standard Gaussian plane into
three cells write \(m_i=\gamma_2(B_i)\), \(C_i=\int_{B_i}x\,d\gamma_2\),
\(W=\sum|C_i|^2\), \(q=\|m-(1,1,1)/3\|_2\). Count each interface
once in the Gaussian perimeter \(P\), using the planar density
\(\rho(x)=\exp(-|x|^2/2)/(2\pi)\). Put \(P_*=3/(2\sqrt{2\pi})\),
the perimeter of the regular centered tripod. The corresponding
first Hermite weight is \(P_*^2\).

**CPV1.** With arbitrary masses, including zero masses,
\[
              P_*^2-W\ \le\ \frac{100}3(P-P_*+12q^2).            \tag{1}
\]
Equality requires the regular centered tripod up to symmetries
and null sets.

**CPV2.** For a balanced planar maximizer \(A\) of Gaussian
three-cell agreement at \(r=\cos\theta\), put \(h=\sin\theta\),
\(N_A(t)=1-S_{\cos t}(A)\), \(W_A=2N_A(\theta)-N_A(2\theta)\).
Use \(T\) for the regular simplex. Suppose
\[
           W_A\le W_T,\qquad S'_r(A)\le S'_r(T)                  \tag{C}
\]
at fixed partitions. For \(10^{-7}\le\theta\le1.8\cdot10^{-6}\),
the first Hermite deficit of \(A\) is below \(114h\), its
linear regret in a polar frame is below \(140h\), and the
winner price span is below \(.048h\). There is exactly one
adjusted triple tie, regular in \(B_{.14}\), with three proper
arms of distinct tags and only possible additional binary components.

**CPV3.** Under (C) for \(0<\theta\le1.8\cdot10^{-6}\), the
maximizer is the simplex up to symmetries and null sets. Thus
every nonsimplex [minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
satisfies
\[
                  1.8\cdot10^{-6}<\theta<\arccos(.90264).
\]
For \(0<t\le1.8\cdot10^{-6}\), any failure of three-cell optimality
or uniqueness at an angle in \((0,t]\) forces a strict value failure
in \((t,2t]\).

## The variational problem

The point of (1) is the cost of the perimeter excess. The estimate
in [MR (1)](THREE_CELL_RATIO_REGRET.md#a-perimeter-comparison-without-mass-repair)
uses 600 via [Heilman, Problem 1.4 and Theorem 1.5](https://link.springer.com/article/10.1007/s00526-026-03408-z)
on prescribed masses. Here we minimize in the plane with a quadratic
mass penalty. We derive the needed second variations directly.
Two constant normal motions are corrected by translations. After
summing their second variations the endpoint terms disappear and
the error can be estimated by two matrices of order two.

Take \(a=.06,\ b=24\), and minimize
\[
                    P+\tfrac a2 W+\tfrac b2 q^2 .               \tag{2}
\]
A minimizer exists by local BV compactness and lower semicontinuity,
using a diagonal subsequence on disks and Gaussian integrability
of \(1+|x|\) for the moments. We work at any such minimizer.
The [planar support bound RR13](THREE_CELL_RANK_ROUNDING.md#the-score-area-and-its-multiplicity)
gives \(W\le P_*^2\) without a balance hypothesis. Indeed integrate
the maximum of the three centroid scores, whose mean is the
perimeter of their triangle divided by \(2\sqrt{2\pi}\).
The perimeter is at most \(3\sqrt W\) by the sum of squared sides.
If \(W=P_*^2\), equality requires an equilateral triangle and
assignment to the largest score almost everywhere.

### Mass and perimeter bounds

Write \(\delta=P_*^2-W\), \(p=P_*+aP_*^2/2\).
Comparison with \(T\) gives \(P\le p,\ 12q^2\le p\).
Each mass differs from \(1/3\) by at most \(\sqrt{2/3}\,q\).
For \(I(t)=\phi(\Phi^{-1}(t))\), where \(\phi,\Phi\) are the
standard normal density and distribution function,
\(I''=-1/I\). On this first mass interval \(I>1/5\).
By Gaussian isoperimetry for each cell,
\[
 P\ge\tfrac12\sum I(m_i)\ge1.5(.3635)-1.25q^2 ,
\]
using \(I(1/3)>.3635\). Hence \(q<1/12\).

Apply [Milman–Neeman, Theorem 1.1](https://arxiv.org/abs/1805.10961)
for three positive masses in dimension two. The minimizing translated
tripod at these masses has translation length at most \(3q\).
Indeed the mass map at zero has both singular values
\(3/(4\sqrt\pi)\) by the tripod centroids. Along any unit direction
the vector of second derivatives has norm at most
\(2\sqrt2\phi(1)<.685\). It consists of integrals of \(X^2-1\)
over translated cells, with \(X\) a normal coordinate, and the
positive and negative parts each have integral \(2\phi(1)\).
On the sphere of radius \(3q\) the linear term dominates the
target displacement plus the Taylor remainder, since
\(3/(4\sqrt\pi)-.685/8>1/3\). Homotopy to the invertible
linear map gives the claim, with zero translation at \(q=0\).
Jensen's inequality on the three rays, whose combined first
moment is zero, gives
\[
 P\ge P_*\exp(-9q^2/2)\ge P_*-3q^2,\qquad
                  18q^2\le a\delta .                           \tag{3}
\]
In particular every mass is between .30 and .37.

### Regularity and control at infinity

On each bounded disk the minimizer is locally almost minimizing
for ordinary perimeter. Here are details for the change of density.
If a comparison \(F\) agrees outside a compact subset of the disk,
the change in both penalties is bounded by a disk-dependent constant
times the area of disagreement. Thus the same upper bound holds
for the saving in weighted perimeter. Write \(g=1/\rho\). Apply
that estimate to the partition equal to \(F\) on \(\{g>t\}\)
and to the minimizer elsewhere. For almost every \(t\), the extra
seam costs at most the integral of \(\rho\) over the disagreement
on the level circle, by the BV trace formula. Integrate from zero
to the maximum of \(g\) on the disk. The perimeter difference
becomes the unweighted difference by layer cake, and the seam
bound is at most \(\sup\rho|\nabla g|\) times the area of
disagreement by coarea. All differences are localized to the
disk. This proves the claimed local comparison.

By [Cicalese, Leonardi and Maggi, Definition 5.1 and Theorem 5.2](https://arxiv.org/pdf/1409.6652)
the network consists locally of finitely many \(C^{1,1}\) curves,
with triples at 120 degrees. One can take two chambers and
the third as exterior, truncating the chambers outside a larger
disk if finite Euclidean volumes are required. On an interface
oriented from \(i\) to \(j\) use the unit normal \(n\), unit tangent
\(\tau\), and \(n'=\kappa\tau\) in arclength. Write \(z=C_i-C_j\).
The Euler equation from (2) is
\[
       \kappa-x\cdot n+a z\cdot x+b(m_i-m_j)=0 .                \tag{4}
\]
It holds first weakly on the open arcs. The equation for the
tangent gives smoothness up to the ends and a linear growth
bound on curvature.

Write \(d\nu=\rho\,ds\) on the jumps. We need
\[
                    \int(v\cdot x)^2\,d\nu\le K<1.28            \tag{5}
\]
for each unit \(v\). Set \(X=v\cdot x\) and vary by \(Xv\).
The perimeter derivative is
\(\int[(\tau\cdot v)^2-X^2]\,d\nu\).
The mass derivative has norm below .685 as above. The centroid
derivatives are integrals, in coordinates \(X,Y\), of
\((2X-X^3,Y(1-X^2))\). These components are orthogonal with
squared norms 7 and 2. Bessel's inequality applied to each
indicator bounds the sum of squared derivative norms by 7.
Thus one may take
\[
          K=p+24\sqrt{aP_*^2/18}\,(.685)+1.6a
\]
since \(P_*\sqrt7<1.6\). To justify the variation multiply
the field by a smooth cutoff equal to one on \(B_R\), zero
outside \(B_{2R}\), with gradient \(O(1/R)\).
Its derivative error in perimeter is bounded by a constant
times the perimeter of the annulus. The volume terms converge
by Gaussian domination, and Fatou gives (5). In particular
\(\int(1+|x|^2+\kappa^2)d\nu<\infty\).

## The two translation corrections

For a compact motion write \(f\) for its scalar normal speed
and \(l\) for its tangential speed on each oriented arc.
Put \(d=e_i-e_j\) in label space. The mass and centroid derivatives
are
\[
           Df=\int df\,d\nu,\qquad Cf=\int x d^{\mathsf T} f\,d\nu
\]
where the first integrand means the vector \(d\) times the speed
\(f\). The second variation is
\[
 Q(f,f)+a\|Cf\|_F^2+b|Df|^2,\qquad
 Q(f,f)=\int\big[|f'|^2-(1+\kappa^2)f^2+a(z\cdot n)f^2\big]d\nu
              -\sum_{\rm arcs}[\rho\kappa l f]_{\rm start}^{\rm end}.       \tag{6}
\]
To see this, differentiate first with the mass and centroid
multipliers frozen. The derivative of the left side of (4)
is \(-f''+(x\cdot\tau)f'-(1+\kappa^2)f+a(z\cdot n)f\).
Indeed the curvature derivative is \(-f''-\kappa^2 f+l\kappa'\),
the normal derivative is \(-(f'-\kappa l)\tau\), and the
coefficient of \(l\) vanishes by (4). The endpoint forces sum
to zero. Their derivatives contribute \([\rho(f'-\kappa l)f]\)
per arc since the vertex velocity is shared. Integration by
parts cancels the \(f'f\) term. Differentiating the multipliers
adds the two squares in (6).

In particular for \(T_v=v\cdot n\), the normal speed of a
translation, the frozen bilinear form satisfies
\[
                 Q(T_v,f)=\int(-T_v+a z\cdot v) f\,d\nu .       \tag{7}
\]
This follows directly by translating (4) and the vertex forces.
We use (6)–(7) on constant speeds by tag and translations.
At each triple, three speeds with cyclic sum zero determine
a unique vertex velocity since the cyclic normals sum to zero.
Choose smooth tangential speeds matching the two endpoint
velocities on each arc. These variations are admissible directly
by moving the arcs, keeping the endpoints common. On a compact
support there are finitely many arcs, the angles remain separated
for small time, and the same sides define a competing partition.
This argument only needs piecewise smooth velocities on the arcs.

For clarity about the limit, use a common cutoff \(\chi_R\)
as in (5) on all speeds and vertex velocities. In the polarized
form with a translation one may move the cutoff from the first
slot to the second, since all terms except the gradient product
agree, including the endpoint terms. The difference is bounded
by the integral of a constant times
\(|\nabla\chi_R|(|\nabla\chi_R|+|\kappa|)\) on the annulus for
the speeds used here. It tends to zero by (5). Thus (7) applies
in the limit. The only other endpoint terms used below cancel
in a finite sum before passage to the limit.

By (5) and duality,
\[
                     \|Cf\|_F^2\le2K\int f^2\,d\nu .            \tag{8}
\]
Indeed against a test matrix \(B\) of Frobenius norm one use
\(|x^{\mathsf T}Bd|^2\le2|B^{\mathsf T}x|^2\). The map
\(v\mapsto DT_v\) has full rank. Otherwise for a unit vector
in its kernel, (7) gives \(Q(T_v,T_v)=-\int T_v^2\,d\nu\)
since \(z\) is the centroid matrix times \(d\).
Stability and \(2aK<1\) force \(T_v=0\) on every arc.
The partition would consist of parallel strips.

Here is an elementary exclusion of that case. In the normal
Gaussian quantile coordinate, the intervals of constancy have
length at most .37 and an internal cut at \(t\) costs \(I(t)\).
Take a finite subcollection of cuts with all resulting intervals
of length at most .38, using local finiteness and truncating
sufficiently close to 0 and 1. Minimize the sum of cut costs
on the closed polytope of these lengths with upper bound .38
and sum one. By concavity it suffices to check extreme points.
After deleting zero intervals, the lengths there are .38, .38
and .24 in some order. Thus the cost is at least
\(I(.24)+I(.38)>p\), impossible.

### Summing the two second variations

Choose an isometry \(U:\mathbb R^2\to{\bf1}^{\perp}\subset\mathbb R^3\)
and use the unit vector \(\alpha=U^{\mathsf T}d/\sqrt2\) on each
interface. Denote perimeter averages by brackets, and define
\[
 L=\langle\alpha\alpha^{\mathsf T}\rangle,\qquad
 M=\langle n\alpha^{\mathsf T}\rangle,\qquad
 A=M L^{-1}.
\]
Full translation rank gives invertibility of \(M\), hence of
\(L\). Gaussian divergence gives the centroid matrix
\(-\sqrt2 P M U^{\mathsf T}\) and \(W=2P^2\|M\|_F^2\).
Use the two components of
\[
                 g=\alpha-A^{-1}n,\qquad G=\langle|g|^2\rangle .
\]
Each has zero mass derivative since
\(\langle g\alpha^{\mathsf T}\rangle=0\). The second term is
a pair of translation speeds. For the constant motions
\(\alpha\), the map from the two parameters to the common
velocity at a vertex is orthogonal, as the three cyclic unit
normals and three cyclic label vectors have identical Gram
matrices. Thus \(\sum l f=0\) over the two components on
each incident end. The trace of \(Q\) on \(\alpha\) is
\(-P-\int\kappa^2d\nu-aW\), since \(\int n\cdot z\,d\nu=-W\).

Write \(T=A^{-1}n\) locally for the two translations. In the
trace of (7) paired with either \(\alpha\) or \(T\), the \(a\)
term equals \(-2aP^2\|L\|_F^2\). Indeed the mass derivatives
coincide, their matrix is \(\sqrt2 P U L\), and each translation
has mass derivative equal to minus the transpose of the centroid
matrix applied to its velocity. Also \(\langle T\cdot\alpha\rangle=1\)
and \(\langle|T|^2\rangle=1+G\). Expanding \(Q(\alpha-T,\alpha-T)\)
in trace, using stability and (8), gives
\[
 (1-2aK)PG+\int\kappa^2d\nu\le aP^2 R,\qquad
               R=2(\|L\|_F^2-\|M\|_F^2).                       \tag{9}
\]

## Closing the matrix inequality

Use the traceless matrix \(B(v)=\begin{pmatrix}v_1&v_2\\v_2&-v_1\end{pmatrix}\)
in the sense of a two by two array, so \(B(v)^2=|v|^2 I\).
Write
\[
 L=(I+B(l))/2,\quad d_0=|l|,\qquad
 I-A^{\mathsf T}A=s I+B(v).
\]
The three values of \(e=(\cos2\psi,\sin2\psi)\), with \(\psi\)
the angle of \(\alpha\), are equally spaced and \(l=\langle e\rangle\).

First \(d_0<.248\). Indeed each tag opposite cell \(i\) has
length \(P-P_i\) where \(P_i\) is its cell perimeter. Hence
\(Pd_0=|\sum P_i e_i|\) using the three double-angle vectors
indexed by opposite cell. By (3) the masses are in the range
where \(I''\ge-4\). Subtract the lower bounds
\(I(1/3)+I'(1/3)(m_i-1/3)-2(m_i-1/3)^2\) from \(P_i\).
The residuals are nonnegative. By the tight frame identity
and \(|I'(1/3)|<.432\),
\[
 Pd_0\le 2P-3(.3635)+4q^2+.432\sqrt{3/2}\,q.
\]
Use \(P\le p\) and (3). Also
\[
       P^2 R=P^2(1+d_0^2)-W\ge P^2d_0^2+(1-3(P_*+p)a/18)\delta
                                                               \tag{10}
\]
by (3). It suffices to exclude \(R>0\).

Put \(N=\langle|n-A\alpha|^2\rangle=s+l\cdot v\).
The equality follows from the least squares identity \(AL=M\).
Since \(n-A\alpha=-Ag\), whenever \(\|A\|_{\rm op}^2\le H\)
we have
\[
 N\le HG\le .0433H R,\qquad
 R=(1+d_0^2)N+(1-d_0^2)l\cdot v .                              \tag{11}
\]
The second equality follows by expanding \(2\operatorname{tr}
[L^2(I-A^{\mathsf T}A)]\). Start with \(H=2/(1-.248)\),
since \(\operatorname{tr}(ALA^{\mathsf T})=1-N\le1\).
Now
\[
 \operatorname{Var}(e\cdot v)\le\langle(1-|A\alpha|^2)^2\rangle
                       \le(1+\sqrt H)^2N .
\]
In the opposite direction the smallest eigenvalue of
\(\langle ee^{\mathsf T}\rangle\) is \((1-d_0)/2\).
Indeed doubling the three equally spaced angles again gives
a reflected, rotated copy of the same three vectors. Subtract
the squared mean to get a variance lower bound \(c|v|^2\),
\(c=(1-.248)/2-.248^2\).

Let \(B_0=(1+.248^2)(.0433)H\) and
\(J=(1+\sqrt H)\sqrt{.0433H/c}\). Thus \(|v|\le J\sqrt R\).
Equations (10)–(11) give
\[
 (1-B_0)\sqrt R\le d_0J\le\min(.248,\sqrt R)J.
\]
Whenever \(B_0<1\), we may replace \(H\) by
\(1+1.248(.248)J^2/(1-B_0)\) since
\(\|A\|_{\rm op}^2=1-N+l\cdot v+|v|\).
The successive upper bounds on \(B_0+J\) are
\(1.715,1.301,1.080,.988\). The last contradicts the display
for \(R>0\). Hence \(\delta=0\) by (10), proving CPV1 by the
support equality case. The [directed checker](check_three_cell_centroid_penalty.py)
verifies the scalar estimates.

## Application to noise stability

We use the proofs of [DF1–DF3](THREE_CELL_DIRECTIONAL_FLUX.md)
with the replacements below. Write \(u=1.8\cdot10^{-6}\),
\(9.99\cdot10^{-8}<h\le e=2\sin(\theta/2)\le u\),
\(f=\phi(0)\). Here \(P\) will again denote perimeter except
in the signed arm calculation, where we use the displacement
notation of DF3.

### Keeping the short loops in the perimeter account

As in DF1, [MR5](THREE_CELL_RATIO_REGRET.md#bounding-the-junction-sum-without-separation)
with \((.333332,.417)\) and [NI1](THREE_CELL_NETWORK_INTERACTIONS.md)
with \((.431,.046,.71)\) still give \(Z<25.35\) and a perimeter
excess at most \(3.38h\) before the exterior cutoff. The price
and shift bounds and the relative error \(1900h^2+10^{-20}\)
are checked at \(u\). We can keep the entire \(J_s\) of MR3
on the left. Indeed NI1 takes all nearby second points but
only retained first points after symmetrization. Exclude all
same-short-loop pairs before symmetrizing. This symmetric
exclusion leaves every retained row unchanged. Thus
\[
 P(B)\le P_*+3.39h-J_s,\quad
 D\le5hJ_s+e^{-60.5},\quad
 D_1\le60hJ_s+12e^{-60.5},                                    \tag{12}
\]
where \(B,D,D_1\) are the filled comparison partition, changed
mass and changed first absolute moment of NI2. The loop density
ratio remains below 1.01. Here \(J_s\le J<.6\), so \(D<4h\).

For every such comparison (1) gives
\[
 \delta_A\le\tfrac{100}3(P(B)-P_*)+800D^2+1.7D_1,               \tag{13}
\]
using \(q_B\le\sqrt2 D,\ \|C(A)-C(B)\|_F\le\sqrt2D_1\)
and the support bound. Also \(P(B)\ge P_*-6D^2\) by the
translated tripod estimate in (3), applicable since \(q_B<1/12\).
Thus \(J_s<3.4h,\ D<.0001h,\ D_1<.001h\).
It follows that \(\delta_A<114h\).
Since \(114u<2100\cdot10^{-7}\), the two polar tests of DF1
give \(L(A)<140h\), centroid singular value above .4, and
\(L(B),\mathcal E(B)<.00026\).

For the [translated rounding](THREE_CELL_DIRECTIONAL_FLUX.md#a-first-moment-bound-from-translated-rounding)
use \(\tau=.00062\). The retained-level bound \(D_C\le1101\theta\)
still holds, and \(D_C+.4\tau<.003\) suffices for the translated
tripod estimate. Expand the square before averaging, using
\(\mathbb E[D_C^2 1_{\rm retained}]\le1101u(.64u)\).
The error \(\eta\) in DF1 can therefore be taken to be
\[
       6[(1101u+.8\tau)(.64u)+.16\tau^2]+10^{-24}.
\]
Use \(9.99\cdot10^{-8}\) in the denominator of \(T_9\).
This gives \(|M|<.033\) and price span below \(.048h\).

### The radial initialization and the three arms

Use the last two rows of [SE1](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
with \(e\le u\), but start the improved integral at 600 in
noise units. In both rows the lower bound \(k\) in SE (2)
using .84 satisfies \(400k>100\). Starting at 200 gives area
above 100 at 600, since the initial area is at least one.
Thus the coefficient 1.36 applies thereafter. On the full
physical radii .055 and .01 the resulting area coefficients
are at least .08 and .16 respectively, by
\([k(1-600u/b)/2]^2\) with the improved \(k\).
The initial test through \(600e\) fits inside .01.

For [DF2](THREE_CELL_DIRECTIONAL_FLUX.md#directional-flux-along-an-interface-ray),
the exponents in the conditional density comparison now use
.000024, still giving the integrated constant .411. In the
formula for \(M_b\) replace .00069 by .00149, since
\(1.36(600u+.000024\cdot.2)<.00149\).
In \(V_b\) replace the mass debit \(4u_*\) by \(.0001u\).
Use the same strip, \(y=.09\) and 150 panels, with budget
.00026 and first starting radius .018 instead of .016.
Keep all other entries of the strip table and the one-label
disk table. The two-label tests now cover balls of radius
1.07 centered between \(1.59\) and \(1.59/r\), enlarged to
radius 1.071 at 1.59. In thousandths the rows \(R,d,b,a\)
are
\[
 \begin{array}{rrrr}
 1200&287&15&280\\1500&350&15&345\\1800&480&20&475\\
 2100&690&30&680\\2400&1020&50&950\\2550&1490&70&1000\\
 2670&1820&75&1000
 \end{array}
\]
All three strip and twelve disk costs exceed .00030.
The pure directions propagate since
\(f(1.07-1/1.07)-8u^2-200u^3>.048\), with the cubic moment
and tail bounds in DF2. The wedge removal and the three
receiver tests of DF2 still apply, using \(2.2r-2>.19\)
and \(.14r-3h>.139\). This proves CPV2.

### Integrating the row error and centering the marginal

Restart the [MR4 single-junction calculation](THREE_CELL_RATIO_REGRET.md#cancellation-at-a-single-junction)
with the actual arms. For the same-curve comparison the uniform
\(4000h^2\) loss can be replaced by \(90h^2\) after integration.
Indeed at arclength displacement \(hz,\ |z|\le10\), the two
radii are at most 12. The ratio of the arithmetic to geometric
density mean is a hyperbolic cosine with argument bounded by
\(6h|z|\). The other exponential loss is at most \(72h^2\)
in the exponent as in NI1. The row thus loses at most
\((72+18z^2)h^2\phi(z)\,dz\), even if we charge the entire
line before removing the missing starts. The omitted normal
tail still costs at most \(2\phi(10)/10\).
Keep the MR4 starts and cross terms with \(1\pm121h\), valid
since \(\exp(120u)<1+121u\) and \(120+144u<121\).
With \(\lambda=90h^2+2\phi(10)/10\) we get
\[
 P_0+J_s-P_*\le
 \frac{\lambda P_*+121(3f^3+.116)h^2+10^{-21}h}{1-\lambda}
 <93h^2 .
\]
In (13) use \(P(B)-P_*\le93.1h^2-J_s\), \(D<.0001h\)
and the full \(D_1\) estimate in (12), absorbing \(102hJ_s\)
by the negative term. Thus \(\delta_A<3110h^2\).
The small-deficit polar estimate of MR1 gives \(L(A)<3740h^2\).
The retained orientation error is at most
\((3740+94)h^2+10^{-19}<5.2\cdot10^{-8}\) by DF3.
The .024 depth exclusion now uses just
\(.16\rho(.61)(.014)(.01)^2>3740u^2\).
The .08 bound above suffices for SE (3). Thus the slice,
direction, return and signed-width bounds of DF3 apply.
The checker re-evaluates the width-dependent SE estimates at \(u\).

Use \(P\) now for the vertex displacement norm. For
\(P\le2\cdot10^{-13}\) use UA1. For the remaining displacements
the crude .008 bound for the sum of the three directions in
DF3 is unnecessary. In the notation of
[AS (4)](THREE_CELL_AXIS_SEPARATION.md#estimates-on-the-three-arms),
\[
 f|\sum v_i|\le |I+3p/4|+.75P+2.5\sqrt G
\]
by integrating the ray errors. On \(s\le.5\) use
\(|S(s)|\le s|\sum v_i|+\sqrt{18sG}\), and above .5 use \(3s\).
The width correction to \(|I+3p/4|\) in AS (11) is therefore
at most
\[
 \tfrac14h^2(|I+3p/4|+.75P+2.5\sqrt G)
              +2h^{3/2}\sqrt G+10^{-10}P .
\]
Here the final term covers \((3f/4)h^2 e^{-1/(8h^2)}\).
Using the unrounded coefficients of DF3, the corrected
bound is at most
\(56G+135H+685E+.025P+.085\sqrt G\).
Indeed the first three coefficients before correction are at
most \(1.004(45)+10,\ 1.004(132),\ 1.004(670)\).
Since \(.32(.025)<.009\), [SE (6)](THREE_CELL_SECTOR_ESCAPE.md#use-cancellation-before-estimating-the-diagonal)
and its strict diagonal contradiction follow. DF3 covers the
smaller angles. This proves CPV3, including the witness and
doubled-angle consequences by the same extremal arguments as DF3.

The [unrestricted intervals](THREE_CELL_COVERAGE.md#unrestricted-intervals)
are unchanged. Neither comparison in (C) follows here from
maximality at just one prescribed angle. An unrestricted value
comparison on \((1.8\cdot10^{-6},3.6\cdot10^{-6}]\) remains open.

Run the directed scalar checks with assertions enabled in the
repository environment (python-flint 0.9.0, 176-bit Arb).
The checker imports the NI and SE routines. It checks numerical
inequalities, including the matrix iteration, without verifying
the analytic variations or the imported geometric theorems.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_centroid_penalty.py
~~~
