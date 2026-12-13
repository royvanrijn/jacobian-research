# A collective perimeter bound for arbitrarily close passages

Let \(A\) be a balanced planar Gaussian three-cell maximizer at
\(0<r<1,\ h=\sqrt{1-r^2}\le .008\). Assume
\[
 S'_r(A)\le S'_r(T),\qquad W_A\le W_T,\qquad
 p\text{ an adjusted triple tie},\quad |p|\le .00002 .
\]
Here \(T\) is the regular simplex, the derivative holds the
partition fixed, \(\theta=\arccos r\), and
\(W_A=2N_A(\theta)-N_A(2\theta)\) in terms of angular
disagreement. As before, [RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
supplies both comparisons at a minimum-ratio witness.

Cut the jump graph at any generic radius in \((21.1,22)\)
about zero. Assume no cycle of the cut component of \(p\)
passes through \(p\). Use the [RA3 bridge tree](THREE_CELL_REJOINING_ARMS.md#reading-the-test-from-the-graph-ra3).
On each branch take only the part before its first further
branching, or up to the boundary leaf. A passage is a piece
with two incident bridges at **distinct** attachment vertices.
An ordinary stretch can go directly through a piece with
coincident attachments. All lengths are physical.

**CP1.** The simplex is forced if each branch separately
satisfies any one of the following conditions.

* All its passages are two-edge lenses, each of perimeter at
  most \(.6h\).
* Every passage has outer boundary length at most \(.2h\).
  The internal network may have arbitrary complexity.
* The branch satisfies the [separated lens test LP2](THREE_CELL_LENS_PERIMETER.md),
  including the ordinary two-route option of RA2.

The first two conditions have **no minimum spacing**, no
bound on the number of passages and no bound on their total
length. Under the second condition count only edges incident
to the unbounded face of the individual piece.

**CP2.** One can also divide a branch into consecutive groups
and apply the three conditions separately, with at least \(8h\)
of ordinary stretch between groups. Cut such a stretch in the
middle, leaving at least \(4h\) on each side. In the LP2
condition measure distances to other passages on the original
branch. The last group may end at branching with no gap.

In CP1 and CP2 only passages on the initial branches are
tested. There are no restrictions on later branches, on
other components or outside the cut. Both conclusions allow
the usual symmetries and changes on null sets.
In particular arbitrarily many sufficiently small cycles off
the root cannot by themselves obstruct this rigidity argument.
We still need to handle cycles through the root, larger or
mixed closely spaced passages outside these conditions, and
the absence of a central tie.

## Two ingredients of the comparison

We remove the insides of a whole group from the missing
label. A localized stability inequality bounds the **total**
conditional probability removed, even for pieces close in
the plane but far apart on the graph. Along the branch the
remaining perimeter is large on the union of neighborhoods
of the passages. That union can be much shorter than the
sum of the neighborhoods. In that case interactions between
different passages become important. A Gaussian convolution
square trades the perimeter of the union against those
interactions without any packing assumption.

Use the following constants. The first two types of group
in CP1 will be called the lens and general cases, respectively.
The letter \(L\) bounds individual outer lengths in units of \(h\).

| Case | \(L\) | \(k_0\) | \(v\) | \(z\) | \(a\) | \(\mu\) | \(C\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Lens | .6 | .75 | 1.24 | .66 | .950 | 1.064 | 4.52 |
| General | .2 | .50 | 1.08 | .62 | .983 | 1.049 | 3.76 |

Write \(f=\phi(0)\), with \(\phi,\Phi\) the standard scalar
Gaussian density and cdf, and \(b=h/\sqrt r\).

## Removing many interiors at once

Fix a group of one of these two types. Write \(i,j\) for the
ordered sides of the ordinary stretches and \(k\) for the
remaining label. Each piece after deleting bridges is
bridgeless. Both attachments are on its unbounded face since
the two incident bridges lead out to the cut without meeting
the piece again. As in RA3 the exterior walk between the
two bridge stubs has one adjacent label on each side, \(i\)
on one walk and \(j\) on the other. The two walks are
edge-disjoint since an edge repeated on the exterior would
be a bridge. Erase loops on each to obtain two simple
routes, of combined length at most \(Lh\).

Fill all bounded faces of each such piece and remove the
resulting closed regions from \(A_k\), leaving \(F\).
The reduced boundary of \(F\) consists of actual \(k\)-interfaces
off the filled regions up to length zero. Indeed neither
exterior trace is \(k\), and the vertices are negligible.
This also covers other components inside the regions.
Each filled region of outer length \(l\) has area at most
\(l^2/(4\pi)\) by planar isoperimetry and diameter at most
\(l/2\) by the closed exterior walk and convex hull.

### A uniform conditional area bound

Let \(\Gamma\) be the union of these outer boundaries,
\(\xi=x/b,\ d\sigma=d\mathcal H^1(x)/b\) on \(\Gamma\).
For every \(u\in\mathbb R^2\),
\[
             \int_\Gamma e^{-|\xi-u|^2}\,d\sigma
                    \le \frac{1.004}{k_0 f}.                  \tag{1}
\]
To see this apply [JA6](THREE_CELL_JUNCTION_ARCLENGTH.md#two-arms-from-the-same-small-region)
with scalar amplitude \(V=e^{-|\xi-u|^2/2}\).
The normalized gradient is at most one and
\(\sqrt r\exp[(1-r)|x|^2/(2(1+r))]<1.004\) on the cut.
In the lens case orient both tags toward \(k\). The matrix
of half incidence dot products has diagonal 1 and
off-diagonal \(1/2\), and dominates the constant matrix
of entries \(3/4\) as a quadratic form. In the general
case sum the two tests with the unit directions of
[OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md).
The resulting three-tag matrix has diagonal 1 and other
entries \(1/4\), and dominates the constant matrix of
entries \(1/2\). The remaining kernel
\(e^{-|\xi-\eta|^2/2}\) is positive semidefinite and
dominates \(V(\xi)V(\eta)\) as a quadratic form by the
constant term in the tensor expansion about \(u\).
Consequently JA6 gives
\(1.004\int V^2\ge k_0 f(\int V^2)^2\), proving (1).

For any physical center \(y\), average (1) over
\(u\sim N(y/b,(rv-1/2)I_2)\). The resulting kernel is
\((2rv)^{-1}e^{-|x-y|^2/(2vh^2)}\). Thus
\[
 \int_\Gamma e^{-|x-y|^2/(2vh^2)}
             \frac{d\mathcal H^1(x)}h\le\frac{2.008v}{k_0 f}.
\]
For \(x\) on a given outer boundary and \(x'\) in its fill,
\[
 e^{-|x'-y|^2/(2h^2)}
 \le e^{L^2/(8(v-1))}e^{-|x-y|^2/(2vh^2)}
\]
by the diameter bound and the weighted square inequality.
Average in \(x\) on that boundary, multiply by the area
bound divided by \(2\pi h^2\), then sum. Under **every**
\(N(y,h^2I_2)\) the removed mass is at most
\[
 \delta=\frac{L}{4\pi}\,f\,\frac{2.008v}{k_0}
                  e^{L^2/(8(v-1))}.                           \tag{2}
\]
This is below .07628 in the lens case and .02932 in the
general case. It uses no estimate for the number of pieces.

### Where to take the exterior interaction

For receiver \(x\) write \(g_x\) for the \(N(rx,h^2 I_2)\)
density. At an attachment both \(A_k\) and its complement
have conditional probability above .331 by
[JA3](THREE_CELL_JUNCTION_ARCLENGTH.md#the-initial-cost-at-a-junction).
In the lens case the same holds everywhere on the two sides.
In the general case every point on either route lies within
\(Lh/2\) of an attachment. Thus on both routes the probabilities
of \(F\) and \(F^c\) exceed \(\Phi(-z)\). For this use
\[
 \bar\Phi(z-\epsilon)<.331-\delta,\qquad
 \epsilon=0\text{ for lenses},\quad \epsilon=L/2\text{ otherwise},
\]
and the halfspace shift bound as in LP2.
Use both routes and the ordinary points within \(2h\) along
the branch of some group passage, stopping at the group ends.
For each such ordinary point take distance \(th\) to the
nearest attachment along its ordinary stretch, and put \(t=0\)
on the routes. By the same shift bound and
[conditional Gaussian isoperimetry, LP (3)](THREE_CELL_LENS_PERIMETER.md#the-perimeter-payment-in-the-remaining-case),
\[
        h\int_{\partial^*F}g_x\,d\mathcal H^1
                      \ge f e^{-(z+t)^2/2}.                    \tag{3}
\]
The perimeter inequality here is the standard normal case
of [Borell, Theorem 3.1](https://dornsife.usc.edu/sergey-lototsky/wp-content/uploads/sites/211/2023/06/Borell-Subspace-original.pdf)
after translation and scaling as detailed in LP2.

Reserve .92 of the actual interaction with first point
in this union and second point on \(\partial^* F\).
Each first point is used only once, regardless of ties
for the nearest attachment. These ordered charges are
disjoint across groups, including the first-point patches
of LP2 groups. They use no pair internal to the selected
routes and ordinary stretches of this group.

## The selected path and its surface comparison

As in LP2, work with the positive actual surface functional
of OA2, scaled by \(h\). Retain \(Q=H+.04E\) of
[the LP2 recovery proof](THREE_CELL_LENS_PERIMETER.md#the-surface-amount-needed-for-rigidity).
Choose the shorter of the two routes through each passage,
breaking ties once. Mark only ordinary stretches. Continue to
20, stopping even within a passage. If the first branching
is reached earlier, choose the final continuation fairly
as in RA3 and take it through length 21. For LP2 groups
use their original choices and stopping convention instead,
including their terminal exception. All choices remain
embedded triples. Unchosen routes can meet the chosen ones
at vertices. Surface allocations ignore vertices.

For the following calculations multiply scaled interactions
by \(\sqrt r/f\) times \(2\pi\). Against physical arclength
the resulting kernel, without tags, is exactly
\[
 w(x)w(y)G_b(|x-y|),\qquad
 w(x)=e^{-|x|^2/(2(1+r))},\quad G_b(t)=b^{-1}\phi(t/b).
\]
On a selected path write \(w_s=w(x(s))\) for arclength \(s\)
from \(p\). In the selected interval \(I\) of the group
write \(U\) for its passage parameters and \(O=I\setminus U\).
An empty interval needs no comparison.

On same-arm ordered pairs it suffices to cover the density
\[
                         2w_s w_t G_b(s-t).                   \tag{4}
\]
Indeed relative to the reference same-ray Gaussian the
untagged ratio in (4) is the exponential of
\[
 M=\frac{s^2+t^2-|x(s)|^2-|x(t)|^2}{2(1+r)} .
\]
Thus (4) supplies the required linear term \(1+M\) after
dropping the nonnegative chord gain as in [BA1](THREE_CELL_BRANCHING_ARMS.md#recovering-the-frame-before-the-first-split).
We use (4) only for the pairs involving \(U\) within this
interval. On marked same-arm pairs use the original linear
comparison with its full remainder. All other pairs can
still use the logarithmic tangent of LP2.

### Using both sides without matching their lengths

For \(s\) on the chosen route the point of the other route
at equal arclength from the entrance, or at equal arclength
from the exit, has weight at least \(a w_s\). In fact their
distance is at most \(Lh\) and the spatial log weight has
gradient at most \((21+.00002)/(1+r)\) in the region used.
The chosen side has length at most \(Lh/2\) and starts by
length 20. Both routes used in this estimate lie in that
region. Thus \(e^{-.085L}>a\). Also
\[
        |\log w_s-\log w_t|\le .085 |s-t|/b                  \tag{5}
\]
along every selected path. The factor \(.085\) bounds
\((21+.00002)b/(1+r)\).

Between a passage and an earlier stretch use equal distances
from the entrance on both routes. Against a later stretch
use equal distances from the exit. Between distinct passages
use the exit on the earlier one and entrance on the later
one. In every case the chord is at most \(|s-t|\), using
the chosen intervening path. These maps preserve arclength.
Switching which end is used cannot reuse a pair because its
two physical pieces fix the order. The same rule works for
a partially selected last passage.

On \(U\times O\) and its reverse, the available coefficients
after the reserve give at least \(.48(1+a)\) in units
\(w_s w_t G_b(s-t)\), using the lower tag coefficient \(1/2\).
The loss against (4) per order is at most \(\mu\).

On \(U^2\) the integral is at least \(C\) times the untagged
integral in (4), meaning \(C\iint_{U^2}w_s w_t G_b(s-t)\).
Here are the two justifications.

* In the general case first take the full union of the two
  routes of each passage used. Its tag matrix of diagonal
  2 and other entries \(1/2\) dominates the constant matrix
  of entries 1. Positivity of the actual Gaussian kernel
  therefore permits replacing all coefficients by 1 in
  the integral on this union squared. The resulting kernel
  is pointwise positive, so we can restrict to the arclength
  maps above. For two points on one route use the same end
  for both parameters, giving coefficients \(1,a^2\) on
  the two route squares. Between the two routes of one
  passage every chord is at most \(Lh/2\) by going via
  either attachment and taking the shorter connection.
  The two orders thus supply \(2a e^{-L^2/8}\), since
  \(G_b(s-t)\le G_b(0)\). For distinct passages there is no
  exponential loss. Hence \(.96(1+a^2+2a e^{-L^2/8})>C\).
* In the lens case each route has constant tag and the two
  tags are complementary, \(ik\) and \(jk\). Within a passage
  we obtain \(1.92(1+a^2)+.96a e^{-L^2/8}>C\).
  For distinct passages the two equal-tag products may
  instead be the off-diagonal ones. In that case the
  coefficient is at least \(.96[4a+(1+a^2)/2]\).
  This also exceeds \(C\).

Only the comparison remainder reserved by LP2 has been
deducted here. The exterior charges do not use this union
squared, even on unselected routes.

### Other uses of the same ordered interactions

We give the accounting before estimating the group integral.
Write
\[
 P(s)=1_{\{d(s,U)\le2h\}}\exp[-(z+d(s,U)/h)^2/2],\qquad
 \eta=.459 ,
\]
using zero if \(U\) is empty. The physical patch used for
(3) includes the indicated parameters. On ordinary stretches
the distance to the nearest actual passage may be even
smaller. Using the conditional density at the first point,
(3) supplies at least \(.46\sqrt r\,w_s^2 P(s)\) per selected
parameter, since \(e^{-|x|^2/2}\ge w(x)^2\). On \(U\)
the other route, mapped from the entrance, gives at least
\(a^2\) times this same bound. These estimates hold after
averaging over any preceding random choices, because the
actual charges are on fixed physical sets and each choice
uses at most that charge.

After all other interactions are accounted for we can retain
at least
\[
 \eta\int_I w_s^2 P(s)\,ds+
 \eta a^2 e^{-z^2/2}\int_U w_s^2\,ds,                         \tag{6}
\]
with a possible additional debit of \(.003\int_U w_s^2\,ds\)
for CP2. The details follow.

Use the LP2 tangent on remaining ordered pairs. Relative
to the original density \(hc(x,y)K(x,y)\) the base
coefficient is 1 on marked pairs and .96 on pairs involving
an unmarked point. In the latter case double it when a
fair choice is needed for either point to be selected, as
in LP2. Absent pairs still contribute to the .04 reserve.
For the .92 exterior charge reduce the coefficient by a
factor \(1/24\) on affected pairs. This is feasible since
\(.96/24=.04\), and also \(.04(1-b_0)+b_0/24\le1-.92\)
when marked pairs occur with probability \(b_0\).
For a first point on an LP2 patch use its own activation
discount instead, exactly as in LP2. The two sets of
first points are disjoint.

In our scaled units the straight same-ray marginal on a set
of second parameters is at most \(w_s^2/.995\) times their
probability under \(N(rs,h^2)\). Indeed the full-line
marginal is \(\sqrt r\,\phi(s)/f\) and
\(w_s^2\ge .995\,\phi(s)/f\) for \(s\le21\).
Each other ray has marginal at most
\(\tfrac12e^{-(rs/h)^2/2}w_s^2/.995\) by comparison to an
orthogonal ray. Use these bounds as follows.

1. For different arms the .92 charge costs at most
   \(\tfrac12\log(24)<1.6\) in units of the untagged
   reference kernel, with the first point on the patch.
   If a deterministic unmarked passage point is used,
   the .96 coefficient without doubling may itself cost
   \(\tfrac12\log(1/.96)<.021\). Charge this loss to such
   a point, using symmetry if it is second. Across both
   orders it is safe to allow .042. A first point on an
   LP2 patch has its additional activation loss covered by
   LP (5), which only needs the reference marginal and
   applies also to a deterministic partner.
2. On the same arm a selected pair charged in (3) cannot
   be internal to the group. If the partner is on a final
   continuation immediately following this group, use
   the terminal surplus from LP2. At a split \(d<20\) the
   terminal self-square after its ordinary exit losses
   contributes at least \(3.25\) in units
   \(h\phi(d)/(2\pi)\) before the common scaling. The
   .92 charge takes only the order pointing **toward** the
   continuation. Its extra cost in those units is at most
   \(2\log(24)(.446)<3.25\) by the one-way exit estimate.
   The continuation always needs a fair choice. No LP2
   lens uses this terminal payment in this case.
3. For CP2, on same-arm pairs between different groups
   with at least one selected passage point of a lens or
   general group, allocate just \(.02c(x,y)\) relative
   to the untagged kernel for the tangent. This fits even
   after the larger .94 charge and the .04 reserve. It costs
   at most \(2\log(200)<11\) against coefficient 2.
   Charge the whole loss in both orders to a passage point
   of the new group. Its distance in arclength to the
   other group is at least \(4h\), so
   \(44\bar\Phi(4-.085)/.995<.003\) suffices. Here the
   conditional shift \((1-r)s/h\) is below .085. This
   argument includes a terminal continuation of another
   group. It leaves intact the old estimates that already
   charged losses against the rest of the arm.
4. The remaining same-arm .92 charges can start at an
   ordinary patch point and end at an unmarked point of
   another group. Their parameter separation is at least
   \(6h\). The ordinary tangent loss against a fair route
   was already included in LP2. Allow an extra
   \(20\bar\Phi(6-.085)/.995\) times \(w_s^2\) for this
   charge. A marked partner on the same arm has tag \(ij\)
   and cannot be on \(\partial^*F\). All original LP2
   first-point charges not covered in item 3 keep the
   LP2 estimate, since other groups are farther than the
   required \(5.5h\) from a lens using that estimate.

For the local costs in items 1 and 4 use the distance to
the **full** group passage set along the selected path,
before stopping, or the distance to an adjacent attachment
along the ordinary stretch. At such a charged point the
profile in (3) is at least \(e^{-(.66+2)^2/2}\), even if
\(P(s)=0\) because the path stopped early. Also \(s\ge5h\)
since [UC1](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md) puts every
attachment at distance greater than \(.1-5.2h/r-|p|>7h\)
from \(p\).
Thus the reduction from \(.46\sqrt r\) to \(\eta\)
covers both costs, by
\[
 \frac{1.642e^{-(5r)^2/2}+20\bar\Phi(5.915)}{.995}
   <(.46\sqrt r-\eta)e^{-(.66+2)^2/2}.
\]
This proves (6) with the stated CP2 allowance.

## A Gaussian square on the whole group

Write \(K_b\) for convolution by \(G_b\) on the real line,
extending functions by zero off \(I\). Let \(u=w1_U\) and
\(v_I=w1_I\), using \(w_s\) along the path.
Combining the two within-group comparisons and (6), the
net gain before the .003 allowance is at least
\[
 B\langle u,K_b u\rangle-2\mu\langle u,K_b v_I\rangle
 +\eta\int_I w_s^2 P(s)\,ds
 +\eta a^2 e^{-z^2/2}\|u\|_2^2,\qquad
 B=C-2+2\mu .                                                 \tag{7}
\]
In particular the mixed loss concerns the complement of the
**whole union** \(U\). We prove a lower bound
\(.02\|u\|_2^2\) for (7).

Put \(\psi=w\sqrt P\,1_I\). Completing a square using
\(G_b=G_{b/\sqrt2}*G_{b/\sqrt2}\) gives
\[
 B\langle u,K_bu\rangle+\eta\|\psi\|_2^2
       \ge 2\sqrt{B\eta}\langle u,K_{b/\sqrt2}\psi\rangle .
\]
For \(s\in U,\ t\in I,\ x=|t-s|/b\le1.99\), we have
\(d(t,U)/h\le1.001x<2\). Thus after subtracting the
mixed term the inner integral at \(s\), divided by \(w_s\),
is at least the sum over its two directions of
\[
 f\int_0^R D(x)\frac{w_{s\pm bx}}{w_s}\,dx,\qquad
 D(x)=2\sqrt{2B\eta}\,1_{\{x\le1.99\}}
 e^{-x^2-(z+1.001x)^2/4}-2\mu e^{-x^2/2}.
\]
Here \(R\) is the distance to the respective interval end
in units of \(b\). By (5) a common lower bound for the
integrand without \(f\) is \(D(x)e^{-.085x}\) when \(D\)
is positive and \(D(x)e^{.085x}\) otherwise. Call this
function \(D_*(x)\). The ratio of the first term of \(D\)
to the magnitude of the second decreases from above one
to zero. Every initial integral of \(D_*\) is therefore
bounded below by the smaller of zero and its full integral.
This covers endpoints, including a stop cutting a passage.
In each row of the table,
\[
 2\min\left(0,f\int_0^\infty D_*\right)
                  +\eta a^2 e^{-z^2/2}>.02 .                  \tag{8}
\]
Integration against \(w_s^2\,ds\) on \(U\) proves the claim.
It also covers \(U\) empty. Subtracting the CP2 allowance
leaves a nonnegative net comparison on every group.

Summing in expectation gives exactly the linear comparison
and reserve required by LP2. The finite-arm balance and
diagonal argument there gives the simplex. This proves CP1
and CP2.

## Evidence

Run the [scalar checker](check_three_cell_cluster_perimeter.py)
in the repository Python environment with assertions enabled.
It checks both rows with directed ball arithmetic. For (8)
it uses 2000 equal intervals on \([0,1.99]\), taking the
positive Gaussian term at the right endpoint and the
magnitude of the subtracted term at the left. It multiplies
this lower difference by the appropriate exponential at the
right endpoint, and bounds the rest by the exact shifted
normal tail. The continuum estimate and the graph and
surface allocations above are separate analytic arguments.
