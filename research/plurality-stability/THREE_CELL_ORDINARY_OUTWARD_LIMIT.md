# Ordinary outward limits for balanced three-cell maximizers

For every \(0<r<1\), let \(A\) be an actual balanced three-cell
Gaussian noise-stability maximizer in its active plane. Then the
discrete outward limit of its label indicators is an ordinary
partition. In particular, the whole sequence
\(\mathbf 1_A(r^{-n}\,\cdot)\) converges locally in Gaussian and
Lebesgue label distance to this partition, which is invariant
under multiplication by \(r\). The complementary open pure
phases cover the plane up to a null set. The rescaled essential
interfaces converge to their closed complement in local distance
functions.

The key comparison bounds the price of an omitted label using
the value at a pure mass vector. It does not require that this
label already have a pure exterior phase.

## Price bounds from the quota endpoints

Write \(p=(1/3,1/3,1/3)\), \(s=S_r(A)\), and let
\(\beta\) be the centered vector of stationary prices of \(A\).
For a prescribed mass vector \(v\) in the closed three-cell
simplex write \(V_r(v)\) for the supremum of stability at those
masses. The strong supporting inequality at \(p\) gives
\[
 V_r(v)\ \ge\ s+2\beta\cdot(v-p)+(1-r)|v-p|^2                \tag{PE1}
\]
for positive \(v\). This is the global quota support inequality,
which uses full planar centroid rank and the translated energy
Hessian. It applies to the prices of every maximizing partition,
including at a quota with multiple maximizers.
[Strong supporting inequality, VV8](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md#strong-convexity-across-positive-masses)

To reach the closed simplex, an ordinary partition of masses \(v\)
can be repaired to masses \(w\) by changing the labels on a set of
Gaussian measure \(\|v-w\|_1/2\). The change of its stability is at
most \(\|v-w\|_1\), by the union bound in the two Gaussian marginals.
Taking suprema in both directions gives the required continuity.
Thus (PE1) holds at boundary quota vectors as well.

At \(v=e_k\) there is only one label, so \(V_r(e_k)=1\).
At \(v=(e_i+e_j)/2\) with \(i,j\ne k\), the two-cell Gaussian
comparison gives \(V_r(v)=1-\arccos(r)/\pi\). Indeed fixed-mass
binary stability is maximized by complementary parallel
half-spaces, and the two half-spaces at mass \(1/2\) have a
sign-change probability of \(\arccos(r)/\pi\).
The two applications of (PE1) give, for each label \(k\),
\[
 s-1+\frac{\arccos(r)}{\pi}+\frac{1-r}{6}
 \ \le\ \beta_k\ \le\
       \frac{1-s}{2}-\frac{1-r}{3}.                         \tag{PE2}
\]
Here \(|e_k-p|^2=2/3\), and
\(\big|(e_i+e_j)/2-p\big|^2=1/6\).
[Borell comparison, Theorem 1.1 in Mossel–Neeman](https://arxiv.org/pdf/1210.4126)

## Exclusion of fractional exterior phases

The outward threshold theorem supplies, at almost every nonzero
phase \(z\), a constant limiting probability vector \(b=b(z)\)
for the physical Gaussian windows at \(r^{-n}z\).
On its support the adjusted scores \(b_i-\beta_i\) agree
and are maximal. The translated energy floor gives
\[
 F(b):=\sum_i b_i^2-2\beta\cdot b\ \ge\ s+c_A               \tag{PE3}
\]
for some \(c_A>0\), independently of \(z\). Full-support fractional
equilibria have already been excluded by exact translated energy
monotonicity.
[Outward equilibrium, OT1](GAUSSIAN_OUTWARD_THRESHOLD_LIMIT.md#a-unique-equilibrium-on-almost-every-orbit)
[Energy floor and equilibrium formulas, TG10–TG12](GAUSSIAN_TRANSLATED_ORBIT_ENERGY.md#an-energy-floor-from-the-balanced-central-partition)

If \(b\) mixes two labels \(i,j\) and omits \(k\), its support
equations give \(b_i-b_j=\beta_i-\beta_j\) and \(b_i+b_j=1\).
Consequently (PE2) implies
\[
 \begin{split}
 F(b)&=\tfrac12+\beta_k-\tfrac12(\beta_i-\beta_j)^2\\
     &\le 1-\tfrac{s}{2}-\tfrac{1-r}{3}.
 \end{split}                                                \tag{PE4}
\]
Equations (PE3) and (PE4) are incompatible as soon as
\[
                         s\ \ge\ \frac23-\frac{2(1-r)}9.    \tag{PE5}
\]

The regular centered simplex \(T\) gives
\[
              s\ \ge\ S_r(T)\ \ge\
                         1-\frac{3}{2\pi}\arccos(r).         \tag{PE6}
\]
To see this, let \(\delta\in[0,\pi]\) be the smaller angle between
the two correlated planar Gaussian observations. Under a common
uniform rotation the expected number of the three interface rays
crossed by their shorter arc is \(3\delta/(2\pi)\). If the two
observations have different labels, that arc crosses at least one
ray. Also \(\mathbb E\delta=\arccos(r)\): the same common rotation
puts the observations in opposite sides of a fixed half-plane with
conditional probability \(\delta/\pi\). Unconditionally their scalar
normal projections have correlation \(r\), and the disagreement
probability is \(\arccos(r)/\pi\), as follows by writing the two
projections as projections of a standard planar Gaussian on unit
directions of angle \(\arccos(r)\).

At \(r_0=339/500\), the alternating cosine estimate gives
\[
 \cos(5/6)\le1-\frac{25}{72}+\frac{625}{31104}
       =\frac{20929}{31104}<\frac{339}{500}.
\]
Thus (PE6) exceeds \(1-5/(4\pi)>1-25/62\), using
\(\pi>31/10\). This is strictly larger than the right side of
(PE5) at \(r_0\). The derivative of the lower bound (PE6)
on \((r_0,1)\) is \(3/(2\pi\sqrt{1-r^2})>2/9\), the derivative
of the right side of (PE5). This verifies (PE5) throughout
\([r_0,1)\).

Below \(r_0\), the balanced maximizers are regular centered
simplexes by the explicit comparison interval. Their outward
limits are the original simplex indicators. Together these
arguments prove ordinarity at every positive correlation.
The outward threshold theorem gives local weak-* convergence of
the dilated indicators to \(b\), now taking values among the three
vertices. Testing each component against its limiting indicator and
its complement on bounded sets upgrades the convergence to local
label distance. The underlying almost-everywhere physical-window
convergence also becomes strong locally, by the same argument.
[Exact comparison through 339/500](THREE_CELL_CENTRAL_SHIFT_BOOTSTRAP.md)

## Geometric convergence of the essential interfaces

Write \(O_i\) for the strict adjusted-score winners and
\(D_i(x)=\operatorname{dist}(x,O_i^c)\).
The pure-phase theorem gives open, pairwise disjoint sets \(V_i\),
invariant under multiplication by \(r\), such that
\(V_i\) agrees almost everywhere with \(\{b=e_i\}\) and
\[
       r^n D_i(r^{-n}z)\ \longrightarrow\
       d_i(z):=\operatorname{dist}(z,V_i^c)
       \qquad\text{locally uniformly}.                    \tag{PE7}
\]
Because \(b\) is ordinary, \(Z=(\bigcup_i V_i)^c\) is a closed
\(r\)-invariant null set. The convergence of the actual rescaled
partitions is locally uniform in the sense of their winner labels
on every compact subset of \(V_i\): if \(d_i\) is bounded below
there by a positive constant, (PE7) puts the compact subset into
\(r^n O_i\) for all sufficiently large \(n\).
[Pure-phase geometry and exact interior distances, OT8 and OT10](GAUSSIAN_OUTWARD_THRESHOLD_LIMIT.md#interior-geometry-of-the-pure-phases)

To distinguish the essential interfaces from dormant score ties,
let \(P_i\) be the open set of points having an almost-everywhere
label-\(i\) neighborhood, and put
\[
 J=(\bigcup_i P_i)^c,\qquad
 D_i^{\mathrm{ess}}(x)=\operatorname{dist}(x,P_i^c).
\]
Thus \(J\) consists of points at which every neighborhood
contains more than one label on sets of positive measure. It
is the union of the intersections of the essential closed
supports of distinct labels. The strict winners agree with
the indicators almost everywhere, so \(O_i\subset P_i\).
The radius \(D_i^{\mathrm{ess}}(x)\) is the largest radius
of an almost-everywhere label-\(i\) ball centered at \(x\).

Let \(c_i\) be the radius constant in the pure-ball comparison
(OT8). The same conditional Gaussian argument begins with any
almost-everywhere pure ball, since its null complement contributes
zero to the Gaussian probability. It gives
\[
 D_i(x)\le D_i^{\mathrm{ess}}(x)
        \le r D_i(x/r)+c_i.                                \tag{PE8}
\]
Indeed, if \(D_i^{\mathrm{ess}}(x)>c_i\), every observation
whose conditional mean lies within
\(D_i^{\mathrm{ess}}(x)-c_i\) of \(x\) has strict winner \(i\).
If the radius is at most \(c_i\), the upper bound is automatic.
Combining (PE7) and (PE8) gives local uniform convergence of
\(r^nD_i^{\mathrm{ess}}(r^{-n}z)\) to \(d_i(z)\).

For pairwise disjoint open sets, the distance to the complement
of their union is the maximum of the individual interior
distances. At a point inside one set, a closest point of its
complement is on its boundary, outside all the other sets.
Outside the union all the distances are zero. Applying this
observation to \(P_i\) and \(V_i\) proves
\[
        \operatorname{dist}(z,r^n J)
                      \ \longrightarrow\ \operatorname{dist}(z,Z)
              \qquad\text{locally uniformly}.              \tag{PE9}
\]
There is also a bound in one direction in physical coordinates:
\[
         \operatorname{dist}(x,J)
              \le \operatorname{dist}(x,Z)
                             + \max_i\frac{c_i}{1-r}.       \tag{PE10}
\]
For each \(i\), (OT10) gives
\(D_i(y)\le d_i(y)+c_i/(1-r)\). Apply this at \(y=x/r\)
in (PE8) and use \(rd_i(x/r)=d_i(x)\). Taking the maximum
over \(i\) proves (PE10).

These results give an ordinary \(r\)-invariant exterior partition
and a null limiting interface set for every actual maximizer.
They do not provide local analytic regularity of that limiting
interface, nor do they show that the limiting interface consists
of three rays.
