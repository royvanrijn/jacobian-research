# Two boundary paths per arm at a three-cell Gaussian contact

Let \(A\) be a balanced ordinary Gaussian three-cell **global maximizer**
in its active plane, \(T\) the centered regular tripod, and
\(.9335\le r<1\). Derivatives hold the partition fixed. We consider
\[
                        S'_r(A)\le S'_r(T).                    \tag{1}
\]
This sign holds at a tie approached from the right by simplex-optimal
rates and at an interior maximum of the stability advantage. The
[endpoint argument](THREE_CELL_NEAR_ONE_EXACT.md#two-endpoints-of-any-strict-failure-interval)
explains why a strict failure would supply such a nonsimplex maximizer.

Draw three closed wedges of half-angle \(30^\circ\) with axes
\(120^\circ\) apart, centered at the Gaussian origin. Number them
counterclockwise modulo three. Label the reference cells so that
wedge \(i\) straddles the boundary from \(i\) to \(i+1\) in order of
increasing angle.

**Six paths suffice.** In wedge \(i\) ask for two simple proper paths
from zero to infinity on actual interfaces. The first must keep label
\(i\) incident and the second label \(i+1\). The other label may
change arbitrarily along either path. At almost every positive radius
the **last** hit by the first path must have angle at most that of the
last hit by the second, measured relative to the axis. The paths may
coincide in part or in full. Under (1), this forces the tripod up to
symmetries and null sets.

* BP1 gives a sufficient condition using only six open strips of angles
  with prescribed labels. It permits arbitrary networks between them.
* BP2–BP3 prove a surface comparison with a positive cost for extra
  length. It applies to measures, without a stationarity assumption.
* BP4–BP5 allow missing parts of the paths. On every compact correlation
  band in the stated range, paths across one sufficiently large finite
  annulus suffice, with no hypothesis at its center or at infinity.
  At each rate it suffices to cross from \(b=10^{-42}h^{15}\)
  to \(2\sqrt{\log(1/b)}\), where \(h=\sqrt{1-r^2}\).

The [origin arm comparison](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md)
needs no wedges when three paths keep their pair types. A thin third
phase can lower even the optimized
[constant pair direction bound](THREE_CELL_PAIR_SURFACE_WETTING_OBSTRUCTION.md).
Here the direction on a given pair depends on the wedge. The two
boundaries of a third phase enter separately.

## BP1. Obtaining the paths

It suffices that on a narrow open angular neighborhood of each lower
edge the label is \(i\) almost everywhere and on one of each upper
edge it is \(i+1\), at all positive radii. One can equally use narrower
wedges inside the displayed ones, even with different apertures.
There is no requirement on the intervening regions outside the wedges.

Use only the [local structure of the actual jump graph](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#the-local-graph-and-its-three-faces)
from [G20 and the junction analysis](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions).
This part precedes any use of connected winners. The graph is locally
finite, with regular analytic arcs and finite stars, and each component
of its complement has a constant label almost everywhere. Dormant ties
do not cut this complement.

Inside the open wedge let \(I,J\) be the complementary components
containing the strips adjacent to the lower and upper sides. In the
boundary graph of \(I\) every interior vertex has even degree, by
counting changes of membership in \(I\) around the vertex. Each boundary
edge separates different labels. No boundary edge can escape across
a side. At the apex the degree is odd, by counting changes along a
sufficiently small circular arc from the lower to the upper side.
Here the local star meets the small circle once per outgoing branch.
Thus the component through the apex cannot be compact, by the degree
sum formula. It contains a proper simple ray \(P\) from the apex.
Indeed, one may subdivide at successive compact exhaustions to get a
locally finite graph with compact edges, then use an infinite branch
of the tree of simple paths. Local finiteness makes that branch proper.
Similarly obtain \(Q\) in the boundary of \(J\). Paths are parametrized
by arclength and are rectifiable on compact subarcs.

The ray \(P\) separates the wedge into lower and upper sides by the
Jordan curve theorem (add the apex and infinity as distinct endpoints
of the angular strip in log radius). The connected set \(J\) lies on
the upper side, so \(Q\) lies in its closure. To see the last-hit
order at radius \(s>0\), cut the exterior wedge \(|x|>s\) along the
tail of \(P\) after its last hit. This simple crosscut again has a
lower and an upper side. Near every interior point of the tail these
sides agree with the original ones, since the oriented crosscut is
unchanged there. They also agree on sufficiently large circles, where
the discarded initial arc is absent and one may count crossings from
the lower edge. If the last hit of \(Q\) were strictly lower, its
remaining tail would start on the exterior lower side. It cannot
meet the crosscut from that side, even to follow a shared edge, since
it lies in the closed original upper side. Nor can it remain below
all the way to infinity. This proves the order.

## BP2. Surface measures and the radial comparison

Write \(h^2=1-r^2\). Use Euclidean arclength and the kernel
\[
 K(x,y)=c\exp[-(|x|^2+|y|^2-2r x\cdot y)/(2h^2)],\qquad
 c=(2\pi)^{-2}h^{-2}.
\]
Write \(k_b(t,s)\) for this kernel at radii \(t,s\) and angle cosine
\(b\), and \(\langle\ ,\ \rangle,\|\ \|\) for the kernel pairing and
norm. Positive semidefiniteness follows from Mehler factorization or
the exponential series. Set \(D=\iint k_1\,dt\,ds\) and
\(J=\iint k_{-1/2}\,dt\,ds\) on the positive quadrant. By
[OA2–OA3](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#an-unoriented-surface-bound-from-stability),
\(S'_r(T)=6D+3J\).

Retain any measurable portion of the jump set in the wedges. Let
\(P_i,Q_i\) be the arclength measures there incident respectively to
\(i,i+1\) in wedge \(i\). An ordinary \(i,i+1\) edge appears in both.
With \(d_i=e_i-e_{i+1}\) and three unit vectors \(n_i\) at
\(120^\circ\), choose the direction \(n_i\) on pair \(d_i\) in
wedge \(i\), and \(-n_i\) on the two other cyclic pairs there.
Use zero on omitted interfaces. Since \(\sum d_i=0\), the resulting
tensor measure before multiplication by Gaussian density is
\[
       m=\sum_i(-d_{i-1}P_i-d_{i+1}Q_i)\otimes n_i .
\]
For an actual maximizer [WC1](THREE_CELL_WEIGHTED_PERIMETER_CONTACT.md#a-direction-supremum-for-the-correlation-derivative)
gives \(\|m\|^2\le S'_r(A)\). The Gaussian densities on the two
arclength factors are already included in \(K\).

For the lower bound allow arbitrary nonnegative locally finite
\(P_i,Q_i\) of finite kernel energy in their wedges. Each must dominate
arclength on its designated proper simple path, with last hits ordered
as above. Expansion gives
\[
\begin{split}
 \|m\|^2={}&\sum_i(\|P_i\|^2+\|Q_i\|^2+\|P_i-Q_i\|^2)\\
 &+\sum_i\big(\langle P_i,P_{i+1}\rangle+
 \langle Q_i,P_{i+1}\rangle+\langle Q_i,Q_{i+1}\rangle
 -2\langle P_i,Q_{i+1}\rangle\big).                    \tag{2}
\end{split}
\]
For each measure \(M\), let \(B\) put \(dt\) at the last hit of its
path at radius \(t\), and \(E=M-B\). Last-hit times are measurable
by properness and continuity. The radial map is 1-Lipschitz, so
\(B\) is dominated by path arclength (project any Borel subset of
the path onto the radius axis). Thus \(E\ge0\).

First take only the \(B,B\) terms in the second line of (2).
For each cyclic pair at radii \(t,s\) the negatively weighted entry
has the largest angular separation, by the last-hit order. All
separations are in \([\pi/3,\pi]\). The signed sum is at least the
average of the four kernels, since the smallest entry is subtracted
twice. Average also over the three cyclic pairs and both orders
of \(t,s\). The mean separation is \(2\pi/3\), since the offsets
from the axes cancel. Throughout this interval
\[
 \cos u\ge -1/2-(\sqrt3/2)(u-2\pi/3)
\]
with equality only at \(2\pi/3\). Indeed the difference decreases
to zero then increases, by the sine derivative test. Exponentiating
and averaging gives a lower bound \(3J\) after integration. Denote
the surplus over \(3J\) by \(\Delta\). On any compact positive
radius interval, \(\Delta\) bounds below a positive constant times
the sum over cyclic pairs and all four choices of the integrals
\[
      \iint |\alpha_i(t)-\alpha_{i+1}(s)|^2\,dt\,ds,       \tag{3}
\]
where \(\alpha\) denotes signed offset for the chosen last hit.
Indeed the cosine difference from its tangent dominates a positive
multiple of the squared displacement by compactness and its positive
second derivative at contact. Use the exponential tangent at the
reference value as well. The constant is uniform on compact interior
correlation bands.

## BP3. Paying for the remaining length

Drop the three nonnegative difference squares in (2). In each
\(\|M\|^2\) reserve the kernel \(k_{1/2}\) on \(E,E\), possible
because the wedge has width \(\pi/3\). These six reserves pay for
all negative quadratic cross terms. Indeed inter-wedge kernels are
at most \(k_{1/2}\), and this radial kernel is positive semidefinite
by its exponential series. Each reserve is used in exactly one
comparison of the form \(a^2+b^2\ge2ab\) in its kernel norm.

For a linear cross term, one unit of the negative coefficient
\(-2\) is canceled by a positive term at least as large by the
order in the *other* wedge. For example \(E_{P_i}\) sees
\(B_{P_{i+1}}\) at least as strongly as \(B_{Q_{i+1}}\).
For \(E_{Q_i}\) use \(B_{Q_{i-1}}\) against \(B_{P_{i-1}}\).
Two further positive terms remain. Thus per unit of \(E\) at
\(|x|=ht\), in units \(ch e^{-t^2/2}\), the linear cross contribution
is at least
\[
             2R(rt)-R(-rt/2),\qquad
 R(z)=\int_0^\infty e^{-v^2/2-zv}\,dv.                      \tag{4}
\]

Here is the allocation within one \(\|M\|^2\). Write \(M=L+F\)
where \(L\) is arclength on the path, so \(E=(L-B)+F\). Treat
\(F\) as a separate copy even if it charges the same path.

1. Order the two copies of \(L\) by time along the path and double
   the integral on the ordered half. When the earlier point comes
   from \(B\), keep the whole later path. At forward length \(hv\)
   from \(x\), the later point \(y\) has \(|y|\le h(t+v)\) and
   \(|y-x|\le hv\). Writing the exponent numerator as
   \((1-r)(|x|^2+|y|^2)+r|x-y|^2\) gives
   \(K(x,y)\ge k_1(ht,h(t+v))\). This part pays \(D\) exactly
   as a lower bound. It uses no reserved \(E,E\) terms.
2. For \(F\) use the full interaction with \(B\) in both orders,
   worth at least \(2R(-rt/2)\) in the units of (4). This more
   than covers (4).
3. When the earlier point comes from \(L-B\), every last hit at
   radius greater than \(ht\) is still ahead, since the path tends
   to infinity. Keep \(k_{1/2}\) on these later \(B\) points.
   This gives at least
   \[
        2e^{-(1-r)t^2/2}R((1-r/2)t).
   \]
   In addition keep \(K-k_{1/2}\) on **all** later path points.
   This is disjoint from the quadratic reserve and the preceding
   allocations. For \(0\le v\le t/2\), writing \(s=|y|/h\),
   \[
     (x\cdot y)/h^2-ts/2\ge(t^2+s^2-v^2-ts)/2\ge t^2/4.
   \]
   The excess is therefore at least \(K(1-e^{-rt^2/4})\).
   The forward-length bound in step 1 and Jensen on \([0,t/2]\)
   give a further contribution at least
   \[
    t(1-e^{-rt^2/4})
       \exp\big[(r-1/2-(1-r)/4-1/24)t^2\big].
   \]
   This use of last hits permits backtracking of arbitrary length.

For clarity, the sum of step 3 and (4) is strictly positive.
Use \(R(-u)=2R(0)e^{u^2/2}-R(u)\) and Jensen in the half-normal
integral, \(R(u)\ge1.25 e^{-.8u}\) for \(u\ge0\), with
\(2R(0)<2.51\). After division by \(e^{t^2/8}\) it suffices that
\(f(t)+g(t)>2.51\), where
\[
\begin{split}
 f(t)&=t e^{.245t^2}(1-e^{-.23t^2}),\\
 g(t)&=1.25(2e^{-.165t^2-.432t}+2e^{-.125t^2-.8t}
                         +e^{-.125t^2-.4t}).
\end{split}
\]
The following lower bounds use increasing \(f\) at the left
endpoint and decreasing \(g\) at the right. They follow by replacing
\(e^x\) for \(x\ge0\) by its degree 16 Taylor sum from below and
\(e^{-x}\) by its degree 17 sum from below (use degree 16 from
above in the subtraction).

| Interval | \(f\) lower bound | \(g\) lower bound |
| --- | ---: | ---: |
| \([0,1]\) | 0 | 3.10 |
| \([1,1.3]\) | .26 | 2.39 |
| \([1.3,1.5]\) | .63 | 1.98 |
| \([1.5,1.7]\) | 1.05 | 1.63 |
| \([1.7,2]\) | 1.67 | 1.19 |
| \([2,\infty)\) | 3.20 | 0 |

[Exact fraction replay](check_three_cell_six_boundary_paths.py) checks the scalar table and exponent roundings.

Consequently
\[
 \|m\|^2\ \ge\ S'_r(T)+\Delta+
           \sum_M\int w_r(|x|)\,dE_M(x),                    \tag{5}
\]
where one can take
\(w_r(ht)=ch e^{-t^2/2}\min\{R(-rt/2),e^{t^2/8}(f(t)+g(t)-2.51)\}\).
This is bounded below away from zero on bounded disks for compact
interior bands in the stated range.

Under (1) with actual paths, take all the interfaces in the wedges.
There is no excess. By (3) the last hits lie on three rays with a
common angular offset, almost everywhere in radius. No omitted
interface can remain. Indeed adding the two opposite unit directions
in separate tests on an omitted pair and averaging adds twice its
squared arclength kernel norm to the lower bound in WC1. Hence the
indicators are distributionally constant in the three complementary
sectors. Balance identifies the tripod.

### Check against a thin third phase

For each fixed rate here, insert identical thin third-label rectangles
on **all three** rays as in [PW1](THREE_CELL_PAIR_SURFACE_WETTING_OBSTRUCTION.md#the-change-in-the-surface-pairing),
with common axial interval \([a,a+\ell]\) and half-width \(\delta\).
Cyclic symmetry preserves balance. Take \(a\) large, then \(\ell>0\)
small and finally \(\delta>0\) sufficiently small. In the zero-width
surface limit the three linear changes in PW1 add and each is
at most \(-c_a\ell\) for some \(c_a>0\). All quadratic terms,
including those between distinct rectangles, are \(O_a(\ell^2)\)
by boundedness of the kernel on their common compact support.
The three off-diagonal pair integrals are equal by symmetry, so
equilateral directions already optimize among directions constant on
each pair (minimize the squared norm of the sum of three unit vectors).
The strict loss persists for sufficiently small positive width by
convergence of the surface pairings.

In contrast, route the two paths around the lower and upper sides of
each rectangle, splitting each short cap at the axis. These are ordered
at last hits, since their offsets have opposite weak signs. They stay
in the wedges and have positive arclength excess, so (5) gives strictly
more than the tripod derivative. In the zero-width limit the two
measures on each arm coincide again and (2) recovers the tripod value.
This compares two tests on ordinary partitions. The WC1 upper bound
requires maximality.

## BP4. Repairs, finite annuli and the remaining obligation

Keep any portion of the actual interfaces in the wedges as in BP2.
Allow positive measures \(H_M\) to be added to the six measures to
obtain the paths and last-hit order. Write \(m_0\) for the actual
tensor on the retained set and \(m\) for the completed one. Then
\[
 \|m-m_0\|\le \sqrt2\sum_M\|H_M\|
 \le \sqrt{2c}\sum_M\int e^{-|x|^2/(2(1+r))}\,dH_M(x)=:\eta.    \tag{6}
\]
This follows from the kernel norm of a point mass. Let \(U_j\) be
the omitted actual arclength of pair \(d_j\), including everything
outside the wedges. Using independent random signs for the omitted
pairs in WC1 gives
\(\|m_0\|^2+2\sum_j\|U_j\|^2\le S'_r(A)\).
Under (1), (5)–(6) now imply
\[
 \Delta+\sum_M\int w_r\,dE_M+2\sum_j\|U_j\|^2
       \le 2\eta\sqrt{S'_r(T)}+\eta^2.                       \tag{7}
\]
The excess and angular terms here refer to the completed measures.
The six repairs need not themselves form a labelled partition.

## BP5. An explicit cost and annulus

In fact under (1) the following is sufficient for the tripod:
\[
                 \eta\le10^{-40}h^{14}.                       \tag{8}
\]
In particular one can test the actual paths across just
\[
       b\le |x|\le 2\sqrt{\log(1/b)},\qquad b=10^{-42}h^{15}.   \tag{9}
\]
These are conservative sufficient conditions. For (9), require
endpoints on the two circles and interiors in the open annulus.
Extend radially at both ends. The order at the endpoint circles
follows by continuity from the interior since the endpoint hits
are unique. At outer radius \(q\) the cost in (6) is at most
\(6\sqrt{2c}(b+2e^{-q^2/4}/q)\), which suffices for (8).

To prove (8), discard from the retained set everything outside the
union of the six chosen paths and apply (7) afresh. This preserves
domination of each path, since it preserves its measure on that path.
Write \(B_*=4\eta/h\). The right side of (7) is at most \(B_*\),
since \(S'_r(T)\le1/(1-r)\le2/h^2\) by the Hermite expansion.
Use the disk of radius
\[
 R=\sqrt{2\log(10^6/h^2)},\qquad 5<R\le3/h .
\]
The bounds follow from \(h^2<.13\) and monotonicity of
\(u\log(10^6/u)\) on that interval.

**Length and direction of the paths.** For the \(L-B\) part of each
path the weight in (5) may be taken at least
\(10^{-4}ch e^{-R^2}\) in this disk. For \(t\le4\) use the table,
which gives \(f+g-2.51\ge .10\), and \(.10 e^{-6}>10^{-4}\).
For \(t\ge4\), restrict the excess calculation of BP3 step 3 to
\(0\le v\le1\). Before restoring the factor \(ch e^{-t^2/2}\)
the excess minus the negative term in (4) is at least
\[
 2(1-e^{-rt^2/4}) e^{(r-1/2)t^2-(1-r)t-1/2}-2.51 e^{t^2/8}
 \ \ge\ .25 e^{(r-1/2)t^2-(1-r)t}.
\]
Indeed \(rt^2/4>3\) and \((r-5/8)t^2-(1-r)t>4\).
Now \((1-r)(t^2+t)\le h^2t^2\) for \(t\ge4\). This yields the
claimed weight, keeping the previous bounds for \(F\).

Consequently each path has length at most \(R+\delta\) in the disk,
where
\[
 \delta=10^4B_*e^{R^2}/(ch)\le 1.6\cdot10^{-22} h^{10}.
\]
Its first hit \(R\omega\) of radius \(R\) uses at least \(R\) length.
It cannot return to radius \(R-h/2\), as that costs another \(h/2\)
inside the disk. For an earlier point \(x\),
\(|x|+|x-R\omega|\le R+\delta\), hence
\[
             |x-|x|\omega|^2\le 2R\delta+\delta^2 .
\]
Thus throughout \(h/100\le |x|\le R-h/2\) its direction differs
from \(\omega\) by at most \(10^{-8}h^2\) radians, using the chord
bound \(\pi/(2|x|)\) times the displayed distance.

For each of the comparisons (3) on \([h,2h]\) we may use the
coefficient \(10^{-5}c\). In fact the cosine gap dominates
\(.05(u-2\pi/3)^2\). On the left integrate
\(\sin u-\sqrt3/2\ge .4(u-\pi/3)(2\pi/3-u)\), by concavity
after subtracting this quadratic. On the right use \(-\cos u\ge1/2\).
The exponential tangent then gives at least
\(ce^{-6}(.05)r/4\) times each squared difference after averaging
the four entries and integrating (both orders give equal integrals).
The mean offsets on that interval for adjacent wedges therefore
differ by at most
\(\sqrt{B_*/(10^{-5}ch^2)}<10^{-15}h^2\).
Any two of the six means are separated by at most two such steps.
All six paths in the specified annulus consequently lie in the three
angular tubes of half-width \(10^{-6}h^2\) about a common rotation
of the tripod, using one mean as the rotation.

**Omitted interfaces and labels.** Tile the disk by intersecting
it with at most \(64/h^4\) squares of side \(h\), disjoint by a
boundary convention. Within each piece \(K\ge ce^{-R^2-1}\) by
the distance expression of BP3. By Cauchy–Schwarz and (7), total
omitted length in the disk is at most
\[
 \sqrt{(3\cdot64/h^4)e^{R^2+1}B_* /(2c)}
                \ \le\ 2\cdot10^8 h^{-3}\sqrt{B_*}
                \ \le\ 4\cdot10^{-12}h^{7/2}.
\]
In each of the three complementary angular intervals there is a ray
missing the omitted jumps in the annulus, since their angular
projection has length at most \(100/h\) times their length. On
every circle except for radii of total length at most the omitted
length, each complementary arc also misses the omitted jumps.
Here one can include jump vertices and arclength-null exceptions
in the projected sets, since the projections are Lipschitz there.
The clean arcs meet the clean ray in their sector, so the label is
constant almost everywhere on these arcs in each sector. This uses
the actual jump complement, with null-set representatives chosen
constant on each component.

The discarded Gaussian mass is at most
\[
 h^2/20000+e^{3/2}10^{-6}h^2+
       (3/\pi)10^{-6}h^2+4\cdot10^{-12}h^{7/2}<.00006h^2.
\]
These are the small disk, the tail beyond \(R-h/2\), the angular
tubes and the exceptional radii (radial density at most one).
Balance forces three distinct labels. Even twice this error is
less than the [GD1–GD5 distance threshold](THREE_CELL_GAUSSIAN_DISTANCE.md),
so \(A\) is the tripod. This proves (8).

There is also a label-only consequence. Fix any six open strips of
positive angular width as in BP1. Every nonsimplex maximizer under (1)
must disagree with the prescribed labels on a uniformly positive
Gaussian mass in their union, on each compact \(I\subset[.9335,1)\). Otherwise a
[strong maximizing limit](THREE_CELL_NEAR_ONE_EXACT.md#two-endpoints-of-any-strict-failure-interval)
satisfies BP1 and (1), hence is a tripod, contradicting
[uniform local growth](GAUSSIAN_SIMPLEX_DIMENSION_FREE_LOCAL_GROWTH.md).
The derivative sign passes to the limit by the Hermite
expansion, since \(j r^{j-1}\) has uniformly vanishing tail on \(I\).

One may take \(I=[.9335,1-2\cdot10^{-42}]\). The strip mass threshold is qualitative.
It remains to produce suitable paths at a hypothetical contact
or exclude the failures of this geometry. The unrestricted endpoints
in the [coverage table](THREE_CELL_COVERAGE.md) are unchanged.
