# A finite test using many Gaussian rotations

Write \(T(r)\) for regular tripod stability and \(V(r)\) for the
supremum over balanced Gaussian three-partitions in all finite
dimensions. Put \(F=T'(0)=9/(8\pi)\). A failure of **uniqueness**
also matters, so approximating \(V\) to additive accuracy alone will
not suffice.

The key extra variable is the first Hermite weight. At \(r=.9001\)
any planar nontripod matching or beating the tripod satisfies
\[
                        W_1<F-.000113.                         \tag{CR1}
\]
This gives a strict separation to use in finite linear programs on
overlapping rotations. We prove that **some finite level excludes
all such candidates if and only if the tripod is uniquely optimal
at .9001**. The [global price proof](THREE_CELL_D900_GLOBAL_PRICES.md)
establishes uniqueness there, so such a level exists. Its size remains
undetermined. [CT2](THREE_CELL_D900_CONTACT_9025.md) applies the criterion at .9025 with cutoff .0000473.

## A radial bound for the first weight

For a planar competitor put \(R=\sqrt{2t}\), \(d\nu=e^{-t}dt\) and
let \(p_i(t)\) be its three circular proportions. Write \(z_i=p_i-1/3\).
A circular set of proportion \(p\) has first moment of length at most
\(\sin(\pi p)/\pi\) on the unit circle, by maximizing its projection
in its own direction. Hence Cauchy–Schwarz with measure \(R\,d\nu\)
gives
\[
 F-W_1\ \ge\ \frac{\mathbb E R}{\pi^2}\int R
       \left[\frac94-\sum_i\sin^2(\pi p_i)\right]d\nu
 \ \ge\ \frac{3\mathbb E R}{2\pi^2}\int R|z|^2\,d\nu .          \tag{CR2}
\]
Indeed at each radius put \(a=\min p_i\) and let \(u\) be the
difference between the other two proportions. The bracket equals
\[
 (\cos(\pi a)-1/2)^2+\cos(\pi a)(1-\cos(\pi u)).
\]
By the chord of the cosine on \([0,\pi/3]\) and
\(1-\cos(\pi u)\ge2u^2\) it is at least
\((9/4)(1/3-a)^2+u^2\), whereas
\(|z|^2=(3/2)(1/3-a)^2+u^2/2\). The bracket constant \(3/2\)
is attained at \((0,1/2,1/2)\).

For any radial test \(\phi\) and balanced widths put
\(\beta=\int\phi z\,d\nu\). Let \(v\) be the variance of \(\phi\)
under the gamma law of shape \(1/2\) and rate one. Subtract its
mean in the pairing, using balance. Since
\(\int d\nu/R=\mathbb E R=\sqrt{\pi/2}\), weighted Cauchy–Schwarz
and (CR2) give, for \(0<v<\infty\),
\[
                    F-W_1\ge \frac{3}{2\pi^2 v}|\beta|^2.      \tag{CR3}
\]
For the [physical D900 test](THREE_CELL_D900_JOINT_MOMENT_0920.md)
the coefficient exceeds \(.16859\). The checker expands its 48
Laguerre polynomials and evaluates both moments with the exact gamma
moments \((2j)!/(4^j j!)\). On \([.899,.9005]\) a competitive
nontripod has \(|\beta|>.0259\) by the
[inner comparison](THREE_CELL_D900_BAND_09005.md) and
[equal-width rigidity](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences).
This proves (CR1) on that whole band. On \([.892,.920]\) the
[origin-centered comparison](THREE_CELL_D900_ORIGIN_CENTERED_INNER_0920.md)
gives \(|\beta|>10^{-8}\), hence \(F-W_1>1.68\cdot10^{-17}\).
[IB92](THREE_CELL_D900_INNER_0920.md) strengthens this to
\(|\beta|>.001\), hence \(F-W_1>1.68\cdot10^{-7}\) throughout
that band. The latter is a valid cutoff in CR6.

## A linear program on directions

For each unit vector \(u\in\mathbb R^m\) label the Gaussian point
\(Gu\), with a **common** matrix of independent standard normal
entries and one fixed partition. The two labels for \(u,v\) agree
with probability \(S(u\cdot v)\), where
\(S(t)=1/3+\sum_{j\ge1}p_j t^j\), \(p_j=W_j\ge0\),
\(\sum p_j=2/3\). All rotations in the span use the same labels.

At level \(m\ge2\) take a finite \(1/m^2\)-net \(D_m\) of the unit
sphere in \(\mathbb R^m\) in Euclidean distance. For example, round
each coordinate to a multiple of \(1/m^3\) and renormalize, which
moves a unit vector by at most \(\sqrt m/m^3\). Use one probability
variable per three-coloring of \(D_m\). Their sum is one and all
are nonnegative. Let \(C_{uv}\) be the resulting pair agreement
probabilities. Take \(p_1,\ldots,p_m\ge0\) with sum at most \(2/3\).
Set \(f_m(t)=1/3+\sum_{j=1}^m p_jt^j\) and impose
\[
 \left|C_{uv}-f_m(u\cdot v)\right|
                  \le (2/3-\sum_{j=1}^m p_j)|u\cdot v|^{m+1}.                 \tag{CR4}
\]
The constraints are necessary even at negative inner products.
Let \(H_m(r)\) be the maximum of \(f_m(r)+\tfrac23r^{m+1}\).
This uses the convex hull of genuine label assignments as in
[AD3](GAUSSIAN_AGREEMENT_TRIANGLE_DISCRETIZATION.md#a-convergent-hierarchy-using-finite-label-consistency).
Here the variables describe one scalar profile on direction space.
There is no prescribed row mean on the sphere.

**CR5.** For \(0<r<1\), writing \(\delta=2/m^2\),
\[
 0\le H_m(r)-V(r)\le
 \sqrt{2(1/m+2\delta+\delta^2)}
 +\frac43\left[r^{m+1}+
         \frac{3\sqrt{2/m}+\delta}{1-r}\right].                \tag{CR5}
\]
In particular convergence is uniform on compact interior bands.

To prove this, draw a coloring and use the label of the nearest net
point to \(X/|X|\) as a Gaussian partition \(A\) in dimension \(m\).
Break ties in a fixed order. For correlated standard Gaussians
\(X,Y\), let \(t=\widehat X\cdot\widehat Y\) and let \(s\) be the
net inner product. Then \(|s-t|\le\delta\). We have
\(\mathbb E|t-r|\le3\sqrt{2/m}\). Indeed \(X\cdot Y/m\) has mean
\(r\) and variance \((1+r^2)/m\). Its difference from \(t\) is at
most \(\big|1-\|X\|\|Y\|/m\big|\), of expectation at most \(2\sqrt{2/m}\)
by factoring the product difference, Cauchy–Schwarz and
\(\mathbb E(1-|X|/\sqrt m)^2\le2/m\).
For \(j\ge1\), \(|s^j-r^j|\le |s-r|/(1-r)\) by a geometric sum,
also with \(|s|\) in place of \(s\). Thus the objective differs
from \(\mathbb E S_r(A)\) by at most the second term in (CR5).

With \(X,Y\) independent, \(\mathbb Et=0,\ \mathbb Et^2=1/m\).
At this pair (CR4) bounds the agreement by
\(1/3+p_1s+(2/3-p_1)|s|^2\).
Consequently the expected squared deviation of the
three masses from \(1/3\) is at most
\(\tfrac23(1/m+2\delta+\delta^2)\), using
\(p_1\delta+(2/3-p_1)(1/m+2\delta/\sqrt m+\delta^2)\).
Reassigning surplus to deficient cells costs half the mass
\(\ell^1\) discrepancy in label distance and at most twice that in
stability. Cauchy–Schwarz gives the first term of (CR5).
The other direction follows by applying (CR4) to \(Gu\).

## A finite criterion for equality as well as value

Fix any compact \(K\subset(0,1)\). Choose \(\eta>0\) so every
planar nontripod matching or beating the tripod in \(K\) has
\(W_1\le F-\eta\). The two explicit choices above apply on their
stated bands. In general such an \(\eta\) exists by compactness:
\(W_1\to F\) forces convergence in label measure to the tripod
orbit by the first-moment argument in
[PSR3](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md#quadratic-gaussian-three-bubble-stability).
The [uniform local comparison](REAL_POWER_TRIPOD_PHASES.md)
at exponent two excludes those competitors.

**CR6.** The tripod is uniquely optimal throughout \(K\) in every
dimension at least two if and only if, at some finite level,
the constraints with \(p_1\le F-\eta\) have objective strictly
below \(T(r)\) for every \(r\in K\). An empty feasible set counts
as exclusion. For a compact interval a strictly successful level
can also be certified using finitely many rates with a Lipschitz
allowance. On \(r\le b<1\), both the objective and \(T\) have
derivative bounded by \(4/[3(1-b)^2]\) by their series.

If uniqueness fails, choose a nonsimplex maximizer and use
[dimension reduction](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences).
Its planar realization satisfies the cutoff, and \(Gu\) supplies
a feasible law at every level. Conversely assume uniqueness, yet
the test fails along \(m\to\infty\) at rates \(r_m\in K\).
Construct \(A_m\) as in (CR5) and let \(B_m\) be the resulting
balanced partition. Its expected deficit tends to zero.
[Dimension-free compactness away from the orbit](GAUSSIAN_NEAR_MAXIMIZER_COMPACTNESS.md)
forces the orbit distance of \(B_m\) to tend to zero in probability.
The same is true of \(A_m\) by the small expected repair. Orthogonal
projection of the three indicators onto first chaos is contractive,
so \(W_1(A_m)\to F\) in expectation.

But for independent \(X,Y\), independence of radii and directions
gives
\[
 \mathbb E W_1(A_m)=(\mathbb E|X|)^2\mathbb E[t C_{uv}]
                      = p_1+o(1),                               \tag{CR7}
\]
where \(u,v\) denote the two rounded directions. Indeed subtract
\(1/3+p_1t\) inside the agreement, leaving error bounded by
\(\tfrac23[\delta+(|t|+\delta)^2]\). Use
\(\mathbb Et^4=3/(m(m+2))\) by spherical symmetry and
\((\mathbb E|X|)^2/m\to1\). This contradicts the cutoff.

[WC2](THREE_CELL_D900_WEIGHTED.md) proves uniqueness through .9025.
Thus a finite level succeeds on the entire slab [.9005,.9025] with
the CT2 cutoff. On [.9025,.9031] the same conclusion follows
from [AVM2](THREE_CELL_ANGULAR_VARIANCE_MIXTURES.md) using the IB92 first-weight
loss cutoff \(1.68\cdot10^{-7}\). Neither implication specifies the level.
Without a fixed
separation, [bounded rank alone](THREE_CELL_CROSS_ROTATION_LIMIT.md)
can admit arbitrarily small false gains.

## Reproduction

The [exact calculation](check_three_cell_cross_rotation.py)
reads the [physical direction](three_cell_sharp_angular_diagonal.json)
and checks (CR3) and both cutoffs. The [output](three_cell_cross_rotation_checks.txt)
does not concern the feasibility of (CR4).

~~~sh
python3 -B research/plurality-stability/check_three_cell_cross_rotation.py
~~~
