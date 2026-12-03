# Binary collars from short crossings

A short interval of oriented normal control suffices to trace
the curves and exclude a second track. The resulting collar
still has polynomial support. Its smaller absolute prefactor
and a short stress cut reduce the numerical launch radius
for the local microscopic chart.

## Short crossing test in a binary window

In (BP1)–(BP2), the same conclusion holds with
\[
             U_b=10^{150} T_b^4\varepsilon^{-4},
                \qquad T_b=100(b+1).
                                                               \tag{SC1}
\]
To see this, write \(T=T_b\), \(U=U_b\), and
\(\theta=\varepsilon/(10^4 T)\). At each pair tie in \(B_{2T}\)
the recentered \(B_{2U}\) is still binary as in (BP1).
Apply (SL2) with \(L=6\). Since \(e\le U^{-1}\), using
the \(10^{24}U^2\) member of its minimum gives
\[
 \theta_6^4
 \le \frac{65536\pi\exp(72)}{g^2 U}
              \left(4\cdot10^7+\frac{2\cdot10^{47}}{g^2}\right)
 < \frac{10^{125}}{U}<\theta^4 ,
 \qquad g=9\cdot10^{-10}.
\]
Thus all zeroes in the recentered \(B_5\) have oriented
normal error at most \(\theta\), and (SL3) supplies the
unique local graph on the square of half-width \(12/5\)
in the tie normal frame. The (SL1) noise guards follow
from (BP2). Following the graphs in their initial tangent
coordinates to \(s=\pm T\) now works as in (BP1), using
continuation steps of length one. The local square of
half-width \(12/5\) allows these steps. The slope is at most
\(4T\theta<\varepsilon\) and its height relative to its
seed is at most \(4T^2\theta\le4\cdot10^{-6}T\).
In particular all tracked points are in \(B_{2T}\).
At each tracked point the normal segment of half-length
\(21/10\) in the initial frame has the indicated labels
on either side, by the local square and the positive
crossing rule.

Compare the first track, seeded at zero, with a second
track seeded in \(B_{2b}\). If points on
their subarcs \(|s|\le .97T\) are within \(4.2\), compare
the second point with the first-track point at its same
tangential coordinate in the first frame. This first graph
point exists since \(4.2<.03T\). The two points are on the
same normal line, at distance at most
\(4.2(1+\varepsilon)<5\). On the segment between them,
each zero is active in the binary window and has a strictly
positive derivative along the initial normal of the first
track, by (SL2) in the ball about its graph point. Two
different zeroes are therefore impossible. At the common
point the normals of the two curves coincide. Their initial
oriented normals differ by at most \(4T\theta\); the second
curve projects to the first tangent with positive derivative.
Its projected interval includes \([-.97T,.97T]\), since its
seed is at distance at most \(.02T\) from the origin and
its height in its own frame is at most \(4\cdot10^{-6}T\).
The full projected intervals have a connected overlap
containing the coincident point and the projection of
the second seed. Equality of heights on the overlap is
closed and is open in the interior by the implicit
function theorem. The second seed therefore lies on
the first track. In particular distinct tracks have
their measured subarcs separated by more than \(4.2\).

For each track integrate the ordered cut in \(B_T\) as in
(BP1), now using \(|s|\le .95T,\ |z_t|\le3,\ |z_n|\le2\).
The two endpoint tangential coordinates are in
\([-.97T,.97T]\). The crossing interval in the first
normal coordinate has length at least
\(|z_n|-\varepsilon |z_t|\); both endpoints are at
normal distance less than \(2.1\) from their graph
points. The endpoint distance to the initial seed
is at most
\(\sqrt{(.97 T)^2+(4\cdot10^{-6}T+2.1)^2}<.98T\).
The seed has distance at most \(.02T\) from the origin,
so the measured pairs lie in \(B_T\).
Their cut is at least
\[
 1.9T\left[.99\,2\bigl(\phi(0)-\phi(2)\bigr)-.01\right]
              >1.27T .
\]
This uses \(\mathbb P(|Z_1|\le3)>.99\) and
\(\mathbb E|Z_1|<1\). Distinct tracks have disjoint
measured first-endpoint strips, because the two
radii \(2.1\) sum to \(4.2\). Two tracks would then
give more than \(2.54T\) of cut. The constant-fill and
volume-repair estimate of (BP1) gives less than \(2.52T\)
with the smaller support in (SC1), since (BP2) still
implies \(e\le[10^{25}(M+1)(T+1)^2]^{-1}\).
This excludes a second track and proves (SC1) with
the same one-graph and label conclusions as (BP1).
[Binary estimates (SL1)–(SL3), (BP1)–(BP2)](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md)

## Short starting cut in the annular launch

For the specific launch slope bound \(\Lambda=10^{-12}\),
replace the first cut and seed slope parameter of (CB3)
by
\[
            H=10^4,\qquad \theta=10^{-20}\Lambda .
                                                               \tag{SC2}
\]
Keep the two mesoscopic tolerances, \(B=\max(H,S_b)\),
and the scale and noise inequalities of (CB3), with
\(U=10^{150}(100(4B+1))^4(2\theta)^{-4}\).
All descending crossings and graph conditions in (CB3)
are unchanged. Formula (SC1) supplies the initial graph
of slope \(2\theta\) up to half-width \(4B\), where
\(B=S_b=10^{220}\). It supplies the same pure joins
until the first mesoscopic binary fit is available.
Starting with the scale \(10H\), the chained cuts still
have phase depth at least \(t/20\) at each such step,
including the first join. The last join to the launch
tripod uses the same larger scale \(R\) and depth
\(R/(2\cdot10^5)\) as before.

In the force estimate, replace the polynomial bound
\(2\cdot10^{11}/(10H)^3\) for the dyadic Gaussian
tails in (CB3) by their actual majorant. For \(t\ge H\),
\[
 t\exp(-t^2/6400)
  \le 100!\,6400^{100}\,t^{-199}
  \le 10^{-196}(H/t)^{199}.
\]
The sums over dyadic chains, including at most one
truncated last scale, cost less than \(10^{-190}\)
after the factor 2000 in (JD4). The non-Gaussian
chain contributions and the very last join tail
retain the upper bound \(10^5 eR+2\cdot10^{27}/R^3\)
from (CB3). For (JD5) the leading calibration term
is now \(720\theta H^2=7.2\cdot10^{-10}\Lambda\);
\(20eH^2+4He+50H\exp(-H^2/16)\) and the chain errors
leave the total below \(10^{-8}\Lambda\) at the
parameters below. Thus the same force-normal comparison,
the same crossing argument, and (NC1) apply.
[Annular launch and force comparison (CB3)–(CB4)](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md#explicit-annular-graph-collars)

## Launch budget for the local-window fit

The same shorter binary support also reduces the required
chart radius in (BC1). Keep its slope target
\(2\cdot 10^{-42}\) and half-width \(10S_0\).
Formula (SC1) gives \(U_b<10^{1146}\) for that test.
Use
\[
 S_{\rm ch}=10^{1160},\qquad D=10^{1165},
 \qquad b_{\rm ch}=10^{1166}.
\]
Both \(D/16>4S_{\rm ch}\) and \(D/1024>S_0\).
The chart proof uses \(U_b<S_{\rm ch}\) and these
capacity bounds. The other comparisons and score
jets of (BC1) are unchanged with these smaller
radii. Use the same \(a=10^8\) in (LC2). Set
\(R=10^{1185}, h=10^{-900},\Lambda=10^{-12}\).
Assume coarse label mismatch at most \(10^{-1383}\).
For \(e\le10^{-3360}\), the phase density argument
(GS5), applied directly with this coarse bound at
the triple, gives physical pivot norm at most
\(10^{-684}\). With (SC2) the binary support radius is
\(U<10^{1170}\). All launch inequalities (CB3) hold.
The good-shell bound (GS2) is below \(h\) and the
centered correction (GS6) in (GS4) still gives
\(\sqrt{\mathcal J(U)}<10^{-899}\).
Here the relative cut is evaluated on the pinned partition
of (GS4). Formula (LC1) gives the local fit required
in (LC2). The chart, exterior confinement, and
relative comparison (R23) apply as in (LC3).
Thus the refined launch and comparison at this
noise bound need only the stated coarse mismatch
input for arbitrary actual maximizers.
[Good-shell and centered correction](THREE_CELL_NEAR_ONE_GOOD_SHELL.md)
· [Local chart transfer](THREE_CELL_NEAR_ONE_LOCAL_CHART_FIT.md)
· [Scalar checks](check_three_cell_near_one_short_collar.py)
