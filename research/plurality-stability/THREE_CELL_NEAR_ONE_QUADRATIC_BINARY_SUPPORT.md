# Quadratic support for an anchored binary collar

Retain the actual Gaussian maximizer, coarse mismatch and pair-tie setup of (BP1).
Let \(b\ge1\), \(T=100(b+1)\), and
\[
                        U=\max(10^{93},\,10^{34}T^2).
\tag{QS1}
\]
Suppose the ball \(B_{4U}\) has only the two incident labels almost
everywhere. Assume (SL1) with \(R=U,L=6\) also at the centers in
\(B_{2T}\), the cutoff guard \(eU\le10^{-20}\), and
\(e10^{25}(M+1)(T+1)^2<1\). Here \(|x_0|\le M\) is the
original physical center. These explicit conditions also imply all
noise guards used to prove the one-fill upper estimate below (BP3).
Then the square \([-b,b]^2\) in the actual tie normal frame has
exactly one binary graph, separating the indicated phases. Its slope
is at most \(2\cdot10^{-6}\).

## Numerical use of the area of opposite changes

Write \(q_0\) for the adjusted score difference, \(g=9\cdot10^{-10}\)
for the gradient lower bound, and \(N=\nabla q_0/|\nabla q_0|\) at
its zeros. Every zero in the binary ball wins. Otherwise the spectator
strictly wins on a neighborhood and has positive area. More generally
the binary assignment agrees almost everywhere with the two signs of
\(q_0\); a dormant spectator equality does not affect that conclusion.
All zeros in the required interiors are regular by the pair gradient
bound in (SL1)–(SL2). The unit tangent vector \(JN\) is a smooth
vector field on a neighborhood of each compact zero arc.

Use a localized translation of amplitude \(\tau>0\) in direction
\(v\in S^1\), supported in \(B_U\), and let \(E,F\) be the opposite
changes in (SL8). Put
\[
                  B=4\cdot10^7+
                       (1.5\cdot10^{47}/g^2)(eU)^3 .
\]
Equations (SL8)–(SL9) give
\[
                   \tau^{-2}\iint_{E\times F}K\le B/(4U).
\tag{QS2}
\]
Here \(|E|^2+|F|^2\le(|E|+|F|)^2\); the repair coefficient
is \(1.5\cdot10^{23}e^3\), which accounts for the factored
\((eU)^3/U\).

We record how (QS2) bounds the interface measures, including both
endpoint orders. On a strict interior chart of a compact injective
regular arc in \(B_{U/2}\), the map is an exact translation.
With the pair normal pointing up, write the set boundary as
\((s,f(s))\). The new graph height minus the old,
divided by \(\tau\), is \(v_2-v_1f'(s)+o(1)\), uniformly
on each compact tangent interval. The limits of the two one-sided
changed-area measures there are therefore
\((v\cdot N)_+\,d\mathcal H^1\) and
\((-v\cdot N)_+\,d\mathcal H^1\), in the corresponding order.
This follows by integrating continuous test functions over the
vertical segment between the two graph heights. To use several
charts at once, first omit finitely many short intervals around the
chart boundaries of the arc, so its retained pieces have disjoint
tubes. Sum these weak limits and use weak convergence of their
products on compact sets with the continuous kernel \(K\).
Both area measures on these tubes are bounded by the full changed
area measures. Positivity, followed by exhaustion of the omitted
arc lengths, yields
\[
  \iint_{\text{arc}^2}
         K(x,y)(v\cdot N(x))_+(-v\cdot N(y))_+
                \,d\ell_x\,d\ell_y\le B/(4U).
\]
No extraction across a third-label zone is used. Pair-score
regularity and the binary-window assumption are used together here.

If the smaller angle of \(N,N'\) is \(\delta\), direct integration
on the arc where the two projections have opposite signs gives
\[
 \mathbb E_v (v\cdot N)_+(-v\cdot N')_+
  =\frac{\sin\delta-\delta\cos\delta}{4\pi}
  \ \ge\ \frac{|N-N'|^3}{12\pi}.
\]
For the last inequality, both numerators vanish at zero;
the ratio of the derivative of \(\sin\delta-\delta\cos\delta\)
to the derivative of \((2\sin(\delta/2))^3\) is
\(\delta/(6\sin(\delta/2))\ge1/3\).
Averaging by Tonelli gives
\[
                    \iint K\,|N(x)-N(y)|^3 d\ell_xd\ell_y
                               \le12\pi B/(4U).
\tag{QS3}
\]

## Arclength chaining and continuation

Follow the oriented tangent of a zero starting at a point in
\(B_{2b}\), separately in either direction for length \(101T/100\).
Existence up to that length uses the unit speed and regularity
of all local zeros. The arc stays inside \(B_{2T}\), since
\(2b\le.02T\). Before its first return to its seed it is
injective, by autonomous ODE uniqueness. On every injective
initial segment, divide arclength into successive full
intervals of length \(1/4\) and a possible shorter last interval.
For points in neighboring full intervals the distance is at most
\(1/2\), so \(K\ge(4\pi)^{-1}e^{-1/8}>1/16\). The midpoint
density ratio here is at least \(1/2\) by (SL1).

Let \(N_j\) be the mean of \(N\) on the \(j\)-th full interval.
Its product with the next full interval has total arclength
measure \(1/16\). Jensen's inequality for \(|\cdot|^3\),
the lower bound for \(K\), and one order of the adjacent products
in (QS3) give
\[
               \sum_j |N_j-N_{j+1}|^3
                    \le \frac{256\cdot12\pi B}{4U}
                    <\frac{10^{11}}{U}.
\tag{QS4}
\]
There are at most \(5T\) adjacent products. Hölder's inequality and
(QS1) therefore bound the total variation of these interval means by
\[
        ((5T)^2 10^{11}/U)^{1/3}\le(2.5\cdot10^{-22})^{1/3}
                                                      <8\cdot10^{-8}.
\]
By the factored estimate after (SL2) at \(L=6\), normals at two ties
at distance at most \(1/2\) differ by at most
\((10^{64}/U)^{1/4}<10^{-7}\). Use it to compare the
first endpoint with the first mean, and the final endpoint
with the last full mean even when a final partial interval remains.
If there is no full interval, the same pointwise bound applies
directly. The normals thus stay within \(3\cdot10^{-7}\) of
the seed normal, up to and including any first return by continuity.
Such a return is impossible because the tangent has strictly
positive projection on its initial tangent on the entire segment.
Hence each branch extends for the stated arclength. Projection to
the initial tangent covers \([-T,T]\), the slope is at most
\(2\cdot10^{-6}\), and the height from the seed is at most
\(2\cdot10^{-6}T\).

At each point of this graph, every zero of the pair score on the
normal segment of half-length \(21/10\) has strictly positive
derivative in the initial normal direction. This follows by recentering
(SL2) there and using the normal bound for the graph. The unique zero
on the segment is its graph point, and the two half-segments thus
have the indicated labels.

The separation test of (SC1) now keeps the same constants.
Indeed a track through any other zero in \(B_{2b}\) whose measured
subarc \(|s|\le .97T\) approaches within \(4.2\)
of the first measured subarc coincides with the first track
at that position. The projected first-graph point at the same
tangential position exists since \(.03T>4.2\); its distance
from the second point in the normal direction is at most
\(4.2(1+2\cdot10^{-6})<5\). Every zero on that line
segment has the same strictly positive crossing direction by
recentered (SL2). The two projected graphs then coincide
locally, and continue to coincide through their connected interior
overlap up to the projection of the second seed. For this
continuation their projected tangents remain positive: their
normals agree at the first coincidence and each differs from its
own seed normal by less than \(3\cdot10^{-7}\).
Thus distinct tracks have measured subarcs separated by more
than \(4.2\). The ordered-cut lower bound in (SC1)
applies word for word to their first-endpoint strips of half-length
\(21/10\) and slope at most \(2\cdot10^{-6}\).
Each distinct track costs more than \(1.27T\);
the two contributions are disjoint by separation. The same
one-fill estimate from (BP1) gives total cut less than \(2.52T\).
Thus the first graph is the only one in \(B_{2b}\) and
has the asserted square and label properties.

At the anchored seed of the translation-pressure cutoff, retain \(b=4\cdot10^{55}\)
and the weaker allowed slope \(10^{-3}\) in its later estimates.
Then (QS1) gives \(U<2\cdot10^{149}\). Whenever the other
guards and actual binary support are available, the anchored
slope argument and original short-cut estimates thus continue
with this substantially shorter support.

## Composed improvement of the unrestricted interval

The preceding anchored collar and the following two localization
improvements give unrestricted balanced three-cell simplex
optimality and uniqueness for
\[
                        1-\tfrac12\,10^{-940}\le\rho<1 .
\]
They add \(10^{-488}<e\le10^{-470}\) to the interval of
the unpriced-entrance theorem. On that addition use the same
two-stage order, with the first unpriced entrance already
valid on the larger range through \(e=10^{-368}\). In
particular, all later applications of (MF8), (SL1) and (UR1)
that require coarse alignment take place after the first
localization has established \(d\le10^{-8}\).

### Second weighted packing

Write \(10^{-(n+1)}<e\le10^{-n}\), \(470\le n\le488\).
Retain \(M=10(n+1)\), \(L=4(n+1)\), and use
\[
     \alpha=1/10,\qquad \xi=6\cdot10^{-7},\qquad
     S_0=3\cdot10^{83},\qquad \ell_0=10^{-57}.
\]
The sharp ternary smoothing of (DP3) gives area error
\(\xi t^2\) in \(B_{16t}\) on \(eS_0\le t\le\ell_0\).
Specifically, use \(\epsilon=\xi/256\), its associated
\(\lambda,w,t_{\rm trace}\) from (MF1),
\(\delta\le(16S_0)^{-1}\), and the (MF8) transfer with the
original coefficient \(4.56\cdot10^{10}+67(1+M+2)\).
Check \(\delta\le t_{\rm trace}/100\) and
\[
 4\pi K^2\delta^{-1}\exp[-w^2/(2\delta^2)]<\lambda
\]
using \(\exp(-x)\le200!/x^{200}\) at the largest \(\delta\).
The other bounds of the sharp smoothing proof hold at this
\(\lambda\), since \(\epsilon<1\) and the seam bound
\(48^2 K w<\lambda^2\) still holds.
This proof uses the ternary clock-score transformation in
(DP3), so it requires no Taylor smoothing error estimate.

The blended centers still cannot have separation in
\([eS_0,\ell_0]\). In the proof of (PSR2), each would be
within \(4\alpha t\) of the same model apex at their
separation scale \(t\), and \(8\alpha<1\). Their
witnesses are within \(eL\), and \(L/\alpha<S_0\).
The (DP2) density comparison uses
\(\xi<\alpha^2/16384\). All its physical radius and
buffer guards are verified with the new \(\ell_0\).
Keep the weighted count of (ST0). It yields the blend-mass
upper bound \(36\cdot10^{166}e^2(1+10^{123}d)+e^3\)
and a bound \(2\cdot10^{169}e(1+10^{123}d)\) on the
expected nonnegative perimeter variable in (PSR4)–(PSR5).

For the common clocks use the same weighted
\(W(r)=(r+1/16)e^{r/16}\) as in (PSR4).
For \(n=470\) one has \(W(4\sqrt{n+1})<25000<10^{n/100}\).
The derivative in \(n\) of its logarithm is at most
\(1/(2(n+1))+1/(8\sqrt{n+1})<1/100\), so the assertion
extends to larger \(n\). The same weighted tail dominates
the integral outside this radius. The simultaneous
Markov estimate and exact balancing translation yield a
balanced \(B\) with perimeter excess at most
\(2\cdot10^{170}e(1+10^{123}d)\) and
\(d(A,B)\le10^5e^{99/100}\).
The quadratic perimeter theorem (PSR3), together with
this last mismatch term, gives
\[
               d\le 5\cdot10^{88}\sqrt e\,\sqrt{1+10^{123}d}.
\]
Apply \(\sqrt{1+u}\le1+\sqrt u\) and Young's inequality
to obtain \(d\le10^{89}\sqrt e+25\cdot10^{299}e\).
At \(e\le10^{-470}\), this gives
\(d<2.01\cdot10^{-146}\) and \(\sqrt d<1.42\cdot10^{-73}\).
Both are the prior unpriced-entrance chart inputs.

### Shorter chart and common launch

Use \(S_{\rm ch}=10^{150}\), outgoing arm length
\(D=10^{209}\) and observation radius \(10^{210}\).
These retain the (BC1) binary guard \(D/16>4S_{\rm ch}\),
the near ternary guard \(D/1024>S_0=10^{203}\) of that
chart, and the observation allowance \(8D+10^8<10^{210}\).
Here the chart ternary threshold \(10^{203}\) is
independent of the second packing threshold.
Use (QS1) for the \(4\cdot10^{55}\) anchored half-width
in the launch and the chart, with \(U<2\cdot10^{149}\).
All its noise guards hold at \(e=10^{-470}\), and the
chart binary neighborhoods still contain \(B_{4U}\).
The original anchored-slope comparison (AF5) has
forcing below \(10^{-466}\) in these collars.
The squared slope energy is below \((3\cdot10^{-31})^2\),
and the short-cut mismatch from the actual-tie halfplane
is below \(1.6\cdot10^{-18}\) from the same anchored-cut
proof. Thus all calibrated launch and chart normals use
the same actual-tie frame and short-cut error allowances.

For the annular launch take \(R=4.01\cdot10^{235}\) and
\(\alpha=10^{-20},\ \xi=6\cdot10^{-45}<\alpha^2/16384\).
The binary neighborhoods of the annular ties have radius
\(R/100>4U\). At the ternary scale \(R\) replace the
\(\delta\le\lambda^{5/2}/10^{22}\) sufficient estimate of
(MF1) by the sharp smoothing construction of (DP3).
With \(\delta=(16R)^{-1}\) its trace and seam guards
hold, using \(\exp(-x)\le600!/x^{600}\) in the tail bound.
The price and transfer budgets are checked with
\(16eR\) and the existing small prices. In particular
\(2eR<10^{-55}\xi^2\). The same (DP2) and (CB3)
argument now gives the launch tripod and the two-sided
winner-set depth error \(\alpha R\).
As in (OL2), the force sum with the short starting cut
and direct drift terms replaces the sufficient old
\(e R^2\) guard of (CB3). Its bound and phase depths
allow the original annular through-crossing test.
The new observation disk lies within \(B_{R/4}\).

Keep the physical bounded-chart lengths
\(\ell_c=1.1\cdot10^{-62}\) and \(\ell_f=5\cdot10^{-41}\),
the matching tolerances and pure joins,
and the near/far switch and physical buffers of the
unpriced-entrance theorem. The same density and orientation
bounds apply with the retained \(d\). The price estimate
(CF4), in its bounded translation test form, uses the
same \(d\) and centered price cutoff. Its clipped-tail
upper bound remains valid since the new range
has \(e>10^{-488}\). Retain the shell width, step and
taper of the prior proof. In the through-crossing
estimate one may bound \(\sqrt{E_{\rm loc}}<10^{-230}\).
At \(Q=21R/80\) the mass factor in (QJ6) is now below
\(0.97\cdot10^{357}\sqrt{\mathcal J}\).
The corrected taper, quadratic tangential comparison
and price-adjusted pinning give the same cut target
\(51\cdot10^{-54}\), with linear pinning coefficient
below \(1/500\) of that target, and annular error below
\(10^{-220}\) times its square. This uses the positive
quadratic repair allowance exactly as before.
Thus the relative comparison with its exterior and core
coefficients above \(0.00191650\) and \(0.00201255\)
applies and preserves the strict equality conclusion.

The scalar guard replay checks the newly chosen positive
errors at the largest noise length and enlarges the
clock index to the largest supported value where needed.
In the physical fits the largest physical lengths
are checked directly when \(e\) cancels their rescaling
into noise coordinates. All inherited ambient dimension
and discrete low-influence transfer statements apply
with the same rate restriction.

[Binary sliding (SL1), (SL2), (SL8), (SL9)](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md)
· [Short crossing (SC1)](THREE_CELL_NEAR_ONE_SHORT_COLLAR.md)
· [Unpriced entrance and earlier composed result](THREE_CELL_NEAR_ONE_UNPRICED_ENTRANCE.md)
· [Sharper ternary smoothing](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md)
· [Density and weighted packing (DP2), (DP3)](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md)
· [Launch and annular collars (CB3)](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md)
· [Earlier short-cut force guard replacement (OL2)](THREE_CELL_NEAR_ONE_ORIENTED_LOCAL_CHART.md)
· [Composed checker](check_three_cell_near_one_quadratic_binary_support.py)
