# Analytic ends and a junction test for reflection

Fix any \(0<r<1\). Suppose an affine line separates two labels of an
actual balanced planar three-cell Gaussian noise-stability maximizer.
By [affine separation](THREE_CELL_AFFINE_SEPARATION_ALL_CORRELATIONS.md)
the line is centered. In suitable coordinates cell 3 lies above
\(h_+(x)\) on the right and above \(h_-(-x)\) on the left. The base
labels are 1 and 2, respectively. Both outward profiles are analytic up
to zero, with common junction height \(h_0\). Write
\(\sigma^2=1-r^2\), and let \(p_\sigma\) be the centered normal density
of variance \(\sigma^2\).

* **AE1.** Both slopes are bounded. The rescaled heights
  \(r^n h_\pm(r^{-n}z)\) converge locally on the positive axis to
  real analytic profiles \(H_\pm\) satisfying \(H_\pm(rz)=rH_\pm(z)\).
  On a complex neighborhood of each compact positive interval the
  convergence is uniform with error \(O(r^n)\).
* **AE2.** \(H_+=H_-\). In fact for some \(c>0\),
  \(|h_+(x)-h_-(x)|=O(\exp(-cx^2))\) as \(x\to\infty\).
* **AE3.** Unless the separating axis acts by reflection exchanging
  the two base labels, one arm must have **even** first nonconstant
  Taylor order at the junction, and the other must have strictly
  positive slope there. In particular two nonhorizontal arms force
  reflection, even if they return infinitely often to the junction
  height.

AE3 removes the properness hypothesis from the
[odd-order junction test](THREE_CELL_AFFINE_GRAPH_REFLECTION_TESTS.md#the-density-germ-at-the-junction-level).
The [common-level comparison](THREE_CELL_SEPARATED_COMMON_LEVEL.md)
excludes the exceptional departure in the remaining interval, and
[reflection rigidity](THREE_CELL_REFLECTED_SLOPE_ENCLOSURE.md)
then forces the tripod. Existence of a separating line remains
open for the [global comparison](THREE_CELL_COVERAGE.md).

## An unconditional slope bound

Take either outward height \(h\). Put \(\psi=2\Phi-1\). The lower
minus upper score on its graph equals a constant \(\beta\in(-1,1)\)
common to both sides by the
[axis identity](THREE_CELL_AFFINE_GRAPH_REFLECTION_TESTS.md#the-common-height-distribution).
Hence
\[
 \int_0^\infty p_\sigma(s-rx)
       \psi((h(s)-rh(x))/\sigma)\,ds+E(x,h(x))=\beta .       \tag{1}
\]
The remaining half-plane contributes \(E\), Gaussian-small in \(x\)
together with its first partial derivatives, uniformly in the vertical
observation. Its vertical derivative is nonpositive since that side's
contrast is zero below the graph and minus one above it.

Fix \(0<l<r<u<1\) and set \(M(x)=\sup_{lx\le s\le ux}|h'(s)|\).
A rectangle of fixed half-width \(R\) centered at \((rx,rh(x))\)
has conditional probability above \((1+|\beta|)/2\) for large
enough \(R\). For all large \(x\) it is in the positive half-plane
and meets the graph, since otherwise the contrast is constant
there. On an interval of length \(1/(1+M(x))\) starting at the
horizontal coordinate of this meeting point the height differs
from \(rh(x)\) by at most \(R+1\). Thus the absolute vertical score
derivative is at least \(c/(1+M(x))\).

In the horizontal derivative integrate by parts on \([lx,ux]\).
The main term is the integral of \(h'\) against the positive
vertical derivative weight in absolute value, including the same
factor \(r\). The two boundary terms and the omitted derivative
tails are \(O(e^{-c'x^2})\). Implicit differentiation gives
\[
             1+|h'(x)|\le (1+M(x))(1+C e^{-c'x^2}).
\]
On successive blocks \([Xu^{-j},Xu^{-j-1}]\) the comparison uses
only \([lX,Xu^{-j}]\). The product of the loss factors converges.
This proves the slope bound without a limit hypothesis in
[the earlier derivative recursion](THREE_CELL_AFFINE_SEPARATED_ASYMPTOTIC_SLOPE.md#the-slope-bound-from-a-limiting-direction).

The rectangle now gives \(h(rx)-rh(x)=O(1)\), and the vertical
derivative is bounded away from zero. All positive order derivatives
are bounded by implicit differentiation. Every local translated
limit of \(h\), with its height at the center subtracted, is affine.
Indeed the [coupling in (AP5)](THREE_CELL_AFFINE_SEPARATED_ASYMPTOTIC_SLOPE.md#affine-local-limits-and-reflection)
uses only these bounds up to the conclusion that the limiting
derivative is constant. The transitions from \(t\) are dominated
by a constant times \(p_\sigma(s-rt)\) and have a common positive
minorant on compact sets. Two chains return to a common compact set
by the drift of the sum of absolute positions and can couple there
with uniformly positive probability. The bounded derivative
averaging identity iterated along these chains forces constancy.
There is no claim that different sequences give the same slope.

## A complex neighborhood independent of the dilation step

We give details because real smoothness of the limit would not rule
out a zero of infinite order. First, for each fixed \(B<\infty\)
the height extends holomorphically to the strip \(|\Im x|<B\)
sufficiently far to the right. There \(h'\) is bounded by the real
slope bound plus one, and \(\Im h'=o(1)\). To see this, translate
both observation coordinates by \((X,h(X))\) with \(X\to\infty\).
The entire Gaussian score functions are locally bounded on
\(\mathbb C^2\), by taking absolute values in the shifted Gaussian.
Along a subsequence the source graphs around \(rX\), translated
vertically by \(rh(X)\), tend locally to an affine graph. The score
therefore converges on complex compact sets to the Gaussian score
of a half-plane by dominated convergence. Its level through zero is
an affine complex graph with nonvanishing vertical derivative along
it. On a disk of radius \(2B+2\) a fixed small tube about this
graph has exactly one root in each vertical disk for all sufficiently
late translates, by Rouché's theorem. The root is real on the real
axis by uniqueness and equals the given height by strict vertical
monotonicity. Cauchy estimates on a smaller disk give the derivative
claims. Subsequence contradiction and uniqueness on real overlaps
give the strip assertion.

Put \(t_n=r^n\), \(f_n(z)=t_n h(z/t_n)\), and
\(\epsilon=\sigma t_{n-1}\) at step \(n\). In the scaled source
coordinate \(w\) the equation for the next height \(y=f_n(z)\) is
\[
 \int_0^\infty p_\epsilon(w-z)
     \psi((f_{n-1}(w)-y)/\epsilon)\,dw+E_n(z,y)=\beta .       \tag{2}
\]
Here \(E_n\) is the Gaussian integral on the opposite side at
the same scaled width. On a compact positive real interval and
with \(|\Im z|,|\Im y|\) sufficiently small this term is
\(O(e^{-c/\epsilon^2})\), since the cost of the imaginary shifts
is \(\exp(((\Im z)^2+(\Im y)^2)/(2\epsilon^2))\).

We detail a uniform step estimate. On a tapered strip
\[
 D=\{z:|\Im z|<w_*(\Re z)\},\qquad
 w_*(x)=\min(W,\eta(x-a),\eta(b-x))-s
\]
with \(0<a<b\), \(s\ge0\), suppose \(f=f_{n-1}\) is holomorphic,
real on the real interval, \(|f'|\le M\), \(|\Im f'|\le\delta\).
Fix \(M\) two above the real slope bound. Take \(\delta>0\) small
depending on \(M,\beta\), then \(\eta>0\) small with
\(\delta+M\eta<1/4\), and \(W\) sufficiently small depending also
on \(a\). At points with vertical clearance \(w_*(\Re z)-|\Im z|\)
at least \(L\epsilon\), \(L\) sufficiently large, (2) has a
holomorphic branch with
\[
                   |f_n(z)-f(z)|\le C\epsilon .              \tag{3}
\]
The constants are independent of \(W,s,n,L\) once the preceding
upper and lower restrictions hold.

Indeed put \(y=f(z)+\epsilon v\) for bounded complex \(v\).
Deform the real contour near \(x=\Re z\) to the horizontal line
through \(z\) for \(|\Re w-x|\le L\epsilon/4\), then return to
the real axis on each side with imaginary slope of magnitude
\(\eta\). The roof decreases at most at rate \(\eta\), so the
deformed part and the enclosed region stay in \(D\). Outside
this part keep the original real integral. With \(u=\Re w-x\),
\[
 |\Im(w-z)|\le\eta|u|,\qquad
 |\Im(f(w)-f(z))|\le(\delta+M\eta)|u| .
\]
On the unchanged real part the second estimate follows from
\(|\Im f(z)|\le M|\Im z|\). The bound
\(|\psi(v)|\le 1+C|\Im v|e^{(\Im v)^2/2}\), obtained by vertical
integration, gives an integrable majorant \(C e^{-c(u/\epsilon)^2}\)
in the variable \(u/\epsilon\). On bounded scaled segments Cauchy's
estimate on \(f'\) gives
\[
 (f(z+\epsilon q)-f(z))/\epsilon=f'(z)q+O_M(q^2/L).
\]
Thus the equation differs uniformly by \(o_{L\to\infty}(1)+
O(e^{-c/\epsilon^2})\) from
\[
 \mathbb E\psi(f'(z)Z-v)=
 \psi\big(-v/\sqrt{1+f'(z)^2}\big)=\beta,\qquad Z\sim N(0,1).
\]
The identity extends from real slopes by holomorphy. The model
root \(-\psi^{-1}(\beta)\sqrt{1+f'(z)^2}\) is uniformly simple
on the compact slope range. Uniform small circles about these
roots give (3) by Rouché, with the branches glued by uniqueness.
On the real interval the root is the actual graph. At twice the
required clearance, Cauchy's estimate gives
\(|f_n'-f'|\le C'/L\).

Start at \(n=N\) on a strip with \(s=0\). At step \(N+j\) spend
\(2L_j\epsilon_{N+j}\) of vertical clearance by increasing \(s\),
where \(L_j=L_0 j^2\), \(j\ge1\). Choose \(L_0\) large so that
\(\sum C'/L_j<\min(1,\delta/2)\). Choose
\(W=B t_N\) with fixed \(B>4\sigma\sum_{j\ge1}L_j r^{j-1}\).
The fixed-width extension initializes the estimates for \(N\)
large enough, and a neighborhood of any prescribed compact
subinterval of \((a,b)\) survives. Summing (3) proves AE1,
including convergence of all derivatives on smaller neighborhoods.
The scaling identity follows by shifting \(n\) by one.

## The first occurrence of a high level

If a limiting profile is zero identically, the original height is
bounded by AE1 and scaling on one period. The
[limiting-slope theorem](THREE_CELL_AFFINE_SEPARATED_ASYMPTOTIC_SLOPE.md)
already gives reflection in that case. In fact its zero-slope
argument gives the regular tripod, incompatible with a zero profile.

Choose a sign so one signed limit attains a positive value. By
scaling, it attains arbitrarily high positive levels. Both profiles
extend continuously to zero with value zero, and each is nonconstant
and analytic on the positive axis. Take a small closed interval of
positive levels about a regular value of the first signed limit.
The first hitting point is on an increasing branch, and on shrinking
the interval there is a uniform positive horizontal gap before any
other hit. The same holds for its rescaled graphs for large \(n\),
by local \(C^1\) convergence and \(|f_n(z)|\le C(z+t_n)\) on the
positive axis.

For clarity, under the change of scale \(z=t_n x\), the common
height law gives equal superlevel masses at every signed level for
the two scaled graphs under density \(p_{\sigma t_n}\).
Whenever a continuous limiting profile first crosses a regular
level at \(d>0\), these masses \(P_n\) satisfy
\[
             \lim_n -2\sigma^2 t_n^2\log P_n=d^2 .
\]
This follows by integrating from just before \(d\) to infinity
for the upper bound and on a fixed short interval just after \(d\)
for the lower bound. If the second signed limit never reached a
given positive level, its scaling law would make it nonpositive,
and convergence on every compact interval would instead give
infinite rate. Thus we can choose a smaller interval where both
first hits are regular, avoiding the countable critical values.
The first inverse branches coincide there by the rate formula.
Analyticity gives \(H_+=H_-\) everywhere.

Write \(d_n^\pm\) for the corresponding first hits of the two
rescaled graphs. Their superlevel probabilities differ from the
normal tails starting at \(d_n^\pm\) by at most the tail starting
at \(d_n^\pm+\kappa\), for a common \(\kappa>0\). Since both
hits converge uniformly to the same positive inverse branch,
the mean value theorem on the two tails gives
\(|d_n^+-d_n^-|\le C e^{-c/t_n^2}\) uniformly. Bounded slopes give
the same estimate on a fixed real interval for \(f_n^+-f_n^-\).
On a connected common complex neighborhood containing this interval
and one full period \([1,1/r]\) these differences are uniformly
bounded. The two-constants theorem on a bounded subdomain slit along
a smaller real interval propagates the estimate to the whole period
with a possibly smaller exponent. Indeed the harmonic measure of
the slit has a positive minimum on compact subsets off it, and
one may take the slit disjoint from the period by scaling the
chosen levels. Undoing the scaling proves AE2.

## The distribution at a level visited infinitely often

Here we justify use of the junction test even when the height
returns to a bounded level at arbitrarily large arguments. We need
only a common Taylor expansion from the two sides for the tail
contribution to the cumulative distribution, to each finite order.
Critical values of the tail can accumulate. We do not assume a
neighborhood free of them.

Put \(b=\sigma\psi^{-1}(\beta)/(1-r)\) and
\(g_n(z)=t_n(h(z/t_n)-b)\). Write \(H\) for its limit. At a zero
\(z_0>0\) of order \(m\ge2\) of \(H\), set \(A=H^{(m)}(z_0)/m!\).
Then uniformly on bounded complex \(u\)-sets,
\[
      g_n(z_0+t_n u)=t_n^m A\,{\rm He}_m(u)+O(t_n^{m+1}),     \tag{4}
\]
where \({\rm He}_m=e^{-\partial_u^2/2}u^m\) is the monic
probabilists' Hermite polynomial. Simple zeros will be treated separately.

Here are details of the expansion. With \(t=t_{n-1}\), (2) in
centered coordinates has argument
\[
  \psi^{-1}(\beta)+
   \frac{g_{n-1}(z+\sigma t Z)-g_n(z)}{\sigma t}.
\]
On each smaller complex neighborhood, for every fixed \(k\),
\[
 g_n=g_{n-1}+\sum_{j=1}^k t^j B_j(g_{n-1})+O(t^{k+1}).       \tag{5}
\]
The \(B_j\) are analytic functions of jets through order \(j\),
with no dependence on the height itself. To obtain them expand the
implicit equation for \((g_n-g_{n-1})/(\sigma t)\) about the affine
model. On the horizontal contour in a fixed small disk the Taylor
remainder in the argument after order \(k\) is bounded by
\(C t^k |Z|^{k+1}\). For real integration variable \(Z\), the linear
model and exact arguments have imaginary parts bounded by
\(C+\delta |Z|\). Derivatives of \(\psi\) of any fixed order have
Gaussian growth in the imaginary part times polynomial factors,
so Taylor remainders integrate with the indicated order, taking
\(\delta\) small. Outside the disk use the same tapered contour
as for (3), with exponentially small error. Matching powers and
dividing by the nonzero model derivative proves (5). In particular
\(B_1(f)=\sigma\psi^{-1}(\beta)(1-\sqrt{1+f'^2})\).
The linearization at a constant is Gaussian averaging, since
\(\psi'(\psi^{-1}(\beta))\) cancels from the linearized equation.

For precision about the jets, assign weight \(i-1\) to \(f^{(i)}\),
\(i\ge1\). Each \(B_j\) has weight \(j-1\), with analytic dependence
on slope of weight zero. This follows by the factors \(t^{i-1}\)
in the divided Taylor series. Equation (5) gives, on smaller disks,
\[
             g_n=H+\sum_{j=1}^k t_n^j C_j(H)+O(t_n^{k+1}).
\]
Indeed start with \(g_n-H=O(t_n)\), insert the expansion through
order \(k-1\) on the right of (5) for the increment, and sum the
increments from \(n+1\) to infinity with a minus sign. Cauchy
estimates control derivatives of the prior remainders. Each
coefficient of order \(j\) in the increment is divided by
\(r^j-1\). The weight rule persists since replacing \(f^{(i)}\)
by a correction of order \(l\) adds weight \(l\). All corrections
vanish at constants. Their linear parts, including the identity
at order zero, are the coefficients of
\(e^{-t_n^2\partial_z^2/2}H\) as a formal series. Indeed Gaussian
averaging with variance \(\sigma^2 t^2\) sends this series at \(t\)
to the series at \(rt\), and the coefficient recursion is unique.

For \(m\ge2\) expand at zero slope. A degree \(d\ge2\) monomial
in the order \(j\) coefficient uses derivatives of total order
\(j-1+d\). For \(j\le m\), after multiplication by \(t_n^j\)
it is \(O(t_n^{1+d(m-1)})\) at \(z_0+t_n u\), using
\(H^{(i)}=O(t_n^{m-i})\) there. The analytic slope series
converges absolutely with this bound on smaller disks.
Only the linear part remains at order \(m\), proving (4).

Fix a finite level \(v\), in particular \(h_0\). Choose a period
\([a,a/r]\) with nonzero endpoint values of \(H\). On that period
there are finitely many zeros, all of finite order. For some finite
\(K\) and every sufficiently large \(n\), the inverse branches of
\(h(z/t_n)\) at \(v\) are regular, bounded in number, and persist
through \(|v'-v|\le t_n^K\), with derivatives of each fixed order
bounded by a power of \(1/t_n\). We verify this assertion.

* Away from zeros there are no hits. Simple zeros give regular
  branches directly by \(C^1\) convergence.
* Near a multiple zero put \(w=z-z_0\). The same weight count
  shows \(g_n(z)=A w^m(1+O(|w|)+O(t_n/|w|))\) for
  \(C t_n\le |w|\ll1\), with the corresponding derivative
  estimate by Cauchy on disks of radius \(|w|/2\). Take \(C\)
  large. For \(v\ne b\), all hits have
  \(|w|\asymp t_n^{1/m}\), since the equation is
  \(g_n=t_n(v-b)\) and the inner region has size \(O(t_n^m)\)
  in value. The derivative estimate makes each side monotone
  there, uniformly for nearby levels.
* For \(v=b\) take \(K>m\). All hits in the indicated level
  window lie within \(C t_n\) of the zero. By (4) they are
  close in \(u\) to simple Hermite roots. Simplicity follows
  from the Hermite differential equation and uniqueness for
  its initial value problem. Uniform convergence of derivatives
  and compactness give regular branches and no other hits.

In each case the rescaled slope at a hit is bounded below in
absolute value by a power of \(t_n\). Higher inverse derivative
bounds follow by implicit differentiation. This proves the assertion.

On the corresponding physical period the cumulative mass below
\(v'\), under \(p_\sigma(x)\,dx\), therefore has derivatives of
every fixed order on that window bounded by
\(C_j t_n^{-N_j}e^{-c/t_n^2}\), by differentiation at the inverse
branches. Its total mass satisfies the same type of bound. For an
increment \(s\) at \(v\), sum Taylor expansions through any fixed
order over periods with \(t_n^K\ge |s|\). Their remainders of the
next order are summable uniformly. The other periods, including
their omitted Taylor coefficients, contribute less than every
power of \(|s|\). This proves the asserted common two-sided
expansion for the whole tail.

## Recovering the junction

Apply the [density germ argument](THREE_CELL_AFFINE_GRAPH_REFLECTION_TESTS.md#the-density-germ-at-the-junction-level)
on the remaining compact interval, cutting at a period endpoint
away from the junction level. The tail has no jump of integer
Taylor coefficients and no fractional powers. At interior preimages
even orders contribute only noninteger powers and odd orders have
the same integer terms on both sides. At a simple endpoint the
right-minus-left integer series is the series of
\(\int_0^{s(v')}p_\sigma(x)\,dx\) for the analytic local inverse
\(s(v')\) with \(s(h_0)=0\), regardless of the sign of the slope.
Equality of the laws thus identifies both analytic inverse germs
when both slopes are nonzero, giving reflection.

The two endpoint slopes have positive sum by the axis score
derivatives, so one is simple. An odd order \(m>1\) at the other
endpoint would contribute a nonzero coefficient at exponent
\(1/m\) on one side only. At this exponent interior odd-order
terms cancel on adding the two sides, and interior even-order
terms are absent. This contradicts equality of the laws and proves
AE3. In the exceptional even case interior even-order terms can
contribute at the same exponent. The argument does not exclude it.

There is a further necessary coincidence in that case. Let the
exceptional endpoint order be \(m\), even. Among preimages of
\(h_0\) of order an odd multiple of \(m\) and of the same extremum
type as that endpoint, take the largest order \(N\) across the two
graphs. The tail argument makes this a maximum over a finite set, since all sufficiently far hits are simple. In the corresponding
one-sided increment of mass the coefficient of \(|v-h_0|^{1/N}\)
can only come from such preimages of order \(N\). Indeed odd
orders cannot contribute, and an interior even order can contribute
only through an odd numerator. All leading mass coefficients have
the same sign. Hence **both** graphs have an extremum of order \(N\)
at this height and of this type. On the arm leaving with positive
slope it is necessarily interior.
