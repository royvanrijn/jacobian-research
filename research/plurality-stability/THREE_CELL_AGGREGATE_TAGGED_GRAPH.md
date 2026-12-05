# Aggregate tagged trace loss from a signed pair defect

This statement selects a small-slope replacement graph in a protected
binary corridor containing arbitrary spectator islands, lenses and
cycles. The price is a single aggregate residual. This is a geometric
input for (ARL6).

## A tagged graph from pure lateral sides

Let \(A\) be an actual balanced planar three-cell Gaussian maximizer,
\(22/25\le r<1\), and \(h=\sqrt{1-r^2}\).
In Cartesian coordinates \((t,y)\), with \(y\)-direction \(n\), fix
the closed rectangle \(Q=[a,b]\times[-W,W]\). Put
\(H=M+2\) and \(K=2H+12\), and suppose
\[
 Q^+=[a-Kh,b+Kh]\times[-W-Kh,W+Kh]\subset B_M(0).
\]
Throughout \(Q^+\), the strict winner is \(i\) below \(y=-W_0\)
and \(j\) above \(y=W_0\), for \(0\le W_0<W-Kh\).
Let \(k\) be the remaining label, and write \(V_i=T_rf_i-\beta_i\)
for adjusted scores. Assume that for every genuine \(i/j\) tie in
\(Q\), \(h|\nabla(V_i-V_j)|\ge g>0\).
Use the finite regular interface arcs and their endpoint closures
in the protected rectangle, as in the analytic interface description
underlying (G20). Tie sets where the winner does not change are
immaterial.

For a Gaussian pair \((X,Y)\) of correlation \(r\), set
\[
 \begin{split}
 D(X,Y)&=1_{\{A(X)\ne A(Y)\}},\\
 S_{ij}(X,Y)&=\tfrac12\operatorname{sgn}(n\cdot(Y-X))
 [(f_i-f_j)(X)-(f_i-f_j)(Y)],\\
 \mathcal E_Q &=
 \mathbb E_r[1_{\{X,Y\in Q^+\}}(D(X,Y)-S_{ij}(X,Y))].
 \end{split}
\]
The integrand is nonnegative. Let \(\kappa=1/8\),
\(\alpha=\arctan\kappa\), \(b_0=\sin(\alpha/2)\), and let
\[
 \begin{split}
 d_M&=\frac{e^{-M^2/2}}{4\pi^2}e^{-(2H+M)^2/2},\\
 d_*&=\min(1/8,b_0g/64),\\
 c_{M,g}&=d_M\min\left(\frac14,\pi^2(b_0d_*/4)^4\right),\\
 C_{M,g}&=\frac{244(2H+9)}{c_{M,g}}.
 \end{split}
\]
If \(C_{M,g}\mathcal E_Q/h<b-a\), there is a Lipschitz graph
\(y=u(t)\) on \([a,b]\) and a closed nonempty retained set
\(G\subset[a,b]\) such that
\[
 \begin{split}
     &|u|\le W_0,\qquad \operatorname{Lip}(u)\le 49/320<.16,\\
     &|[a,b]\setminus G|\le C_{M,g}\mathcal E_Q/h,\\
     &\mathcal H^1(\{(t,u(t)):t\notin G\})
            \le 2C_{M,g}\mathcal E_Q/h .
 \end{split}                                                    \tag{AT1}
\]
For \(t\in G\), the actual vertical section equals the binary
section of the graph, modulo its single crossing point and
irrelevant score ties. At the crossing the actual traces are
\(i\) below and \(j\) above. The Euclidean mismatch in \(Q\)
is at most \(2W_0 C_{M,g}\mathcal E_Q/h\).

### Charging all defective positions

Call a position defective if it is in the closure of a genuine
spectator jump, or if it is on a regular \(i/j\) edge whose inward
unit normal \(N\) into \(i\) makes angle at least \(\alpha\)
with \(-n\). Charge spectator positions in the closed \(2h\)
neighborhood of \(Q\), and charge tilted pair positions in \(Q\)
whose distance from the spectator jump closure is greater than
\(2h\). Every charged position is within \(|y|\le W_0\).

A charged spectator position \(z\) has at least two active
labels, including the spectator, in the closures of strict
winning sets. The price bound for \(r\ge22/25\), from (VV8)
and the binary endpoint comparison, gives \(T_rf_\ell(z)\ge1/4\)
for each such label \(\ell\). The conditional Gaussian
\(N(rz,h^2I)\) assigns probability at most \(e^{-2}\) outside
\(B_{Hh}(z)\), because \((1-r)|z|\le Mh\).
The conditional density is at most \(1/(2\pi h^2)\).
Each of the two label areas inside this ball thus exceeds
\(h^2/2\), since \(2\pi(1/4-e^{-2})>1/2\).
For \(x,y\) in the ball the joint Gaussian density is at least
\(d_M/h^2\), by \(|y-rx|\le(2H+M)h\) and \(|x|\le M\).
On both ordered products of the two label portions,
\(D-S_{ij}\ge1/2\). Hence the ball square charges at least
\(d_Mh^2/4\).

For a charged tilted pair point \(z\), set
\(v=(N+n)/|N+n|\). Then \(v\cdot N=v\cdot n\ge b_0\).
The open ball \(B_{2h}(z)\) contains only the two actual
labels \(i,j\), up to a null set. Indeed it contains strict
winning points of those labels and no boundary of a
strict spectator region. The score contrast \(\mathcal V=V_i-V_j\)
has Hessian operator norm at most \(2/h^2\). In each unit
direction the Gaussian derivative formula integrates
\(r^2h^{-2}(Z^2-1)\) against a contrast bounded by one.
Set \(d=d_*h\) and \(\rho_*=b_0d/4\). On the balls
\(B_{\rho_*}(z\pm dv)\), the signed linear Taylor term of
\(\mathcal V\) has magnitude at least \(3gb_0d/(4h)\),
whereas the absolute quadratic remainder is at most
\(25d^2/(16h^2)\). The signs are respectively positive
and negative, so the balls are pure \(i\) and \(j\).
Every point of the first ball has larger \(y\) than every
point of the second ball. That is the wrong order for
\(S_{ij}\), giving residual two. Even using the lower
factor \(1/2\) in each order, their product charges at least
\(d_M\pi^2(b_0d_*/4)^4h^2\).

Take a maximal \((2H+4)h\)-separated set of charged positions.
It is finite by bounded planar packing. Its \(Hh\)-balls are
disjoint and each charges at least \(c_{M,g}h^2\), so its
cardinality \(N_0\) is at most \(\mathcal E_Q/(c_{M,g}h^2)\).
Expand these balls about their centers to radii between
\((2H+8)h\) and \((2H+9)h\). Their union covers every
defective position in \(Q\) in its interior, including the
tilted points that were within \(2h\) of a spectator jump.
The margins put these enlarged balls inside \(Q^+\) and
away from the two lateral sides \(y=\pm W\).
Choose the radii generically, so boundaries meet the finite
analytic interface arcs transversely, away from junctions
and circle intersections. A regular arc is either on a
circle of one radius or the critical values of radius
along it have measure zero, which justifies this choice.
Let \(K_j\) be connected components of the closed union.
Their projection lengths and all their displacements are
bounded by \(\operatorname{diam}K_j\), and
\[
           \sum_j\operatorname{diam}K_j
                          \le 2(2H+9)h N_0.                 \tag{AT2}
\]
This follows by chaining intersecting disks inside each
component. In particular the bound is on the total discarded
capacity and has no separate term per original interface cycle.

### A transport bound across any number of disks

For \(t\in[a,b]\) outside the projections of the \(K_j\),
the whole vertical section is binary. Otherwise it would
cross a boundary of a strict spectator region between
the pure lateral sides, contrary to the defective-position
cover. Every crossing along the section is a regular
\(i/j\) crossing with inward normal \(N\) into \(i\),
\(\angle(N,-n)<\alpha\). Traversing the section upwards
each crossing changes \(i\) to \(j\), so there is exactly
one crossing. Denote its height by \(y(t)\).

Let \(s<t\) be two such sections. A \(K_j\) meeting the
longitudinal strip between them is wholly inside that strip
because its projection is an interval. Orient the actual
boundary of phase \(i\) consistently, so that each regular
\(i/j\) arc outside the selected disks points in the positive
longitudinal direction. Every such arc has
\(|dy/dt|\le\kappa\). Contract each \(K_j\) to a vertex.
There are no spectator jumps outside the disks in the strip
and no exits at the lateral sides. At a contracted vertex,
the number of incoming and outgoing arcs equals. On each
closed boundary component of the disk union, the successive
changes of the indicator of \(A_i\) alternate, and these
changes give the two port orientations. Equivalently this
is the zero boundary of the oriented phase boundary
current. The finite directed graph consequently has one
source at \(s\) and one sink at \(t\), and a directed path
between them. Indeed the vertices reachable from the source
would otherwise have net outflow one and no outgoing arc.
Delete any directed loops from the path so it visits each
contracted vertex at most once.

The longitudinal length of its kept arcs is at most
\(t-s+\sum_{\operatorname{proj}K_j\subset[s,t]}\operatorname{diam}K_j\).
The net longitudinal travel is \(t-s\), and each missing
jump in a component can reverse by at most its diameter.
The kept arcs' total transverse travel is at most \(\kappa\)
times their longitudinal travel. Each missing jump has
transverse displacement at most its component diameter.
Thus
\[
 |y(t)-y(s)|\le \kappa(t-s)+(1+\kappa)
           \sum_{\operatorname{proj}K_j\subset[s,t]}
                              \operatorname{diam}K_j.       \tag{AT3}
\]

Put \(\nu=\sum_j\operatorname{diam}K_j\,\delta_{\xi_j}\),
with each \(\xi_j\) in the projection of \(K_j\).
Delete open neighborhoods of the projections of total
length at most \(2\nu(\mathbb R)\), and delete the open
uncentered maximal superlevel
\[
   \left\{x:\sup_{\text{bounded open }I\ni x}
                  \frac{\nu(I)}{|I|}>1/40\right\}.
\]
It has length at most \(120\nu(\mathbb R)\). Indeed any
compact subset has a finite cover by witnessing intervals,
from which disjoint intervals selected greedily in decreasing
length have triple expansions covering the subset. Their
total length is at most \(40\nu(\mathbb R)\). Take the
supremum over compact subsets. For two remaining positions
\(s<t\), intervals just larger than \([s,t]\) show
\(\nu([s,t])\le (t-s)/40\). Equation (AT3) therefore gives
\[
            |y(t)-y(s)|\le
           \left(\frac18+\frac{1+1/8}{40}\right)(t-s)
                            =\frac{49}{320}(t-s).
\]
Interpolate linearly inside each missing interval with two
retained endpoints, and extend constantly on end intervals
with only one retained endpoint. Equation (AT2) and the
length allowance \(122\nu(\mathbb R)\) prove (AT1).
Section agreement outside the holes gives the mismatch
bound because both sections have the pure lateral labels
outside \([-W_0,W_0]\).

## Use with the signed midpoint calibration and (ARL6)

In (NCW2), write \(\mathcal E\) for the full disagreement
minus signed midpoint calibration. Suppose \(Q^+\) is in a
convex protected region where the two other calibrating
cutoffs vanish and \(n\) is the same normal as in (NCW2).
For both endpoints in \(Q^+\), its full residual is
\(D-\eta S_{ij}\), \(0\le\eta\le1\), and
\[
                     D-\eta S_{ij}\ge \tfrac12(D-S_{ij}).
\]
If \(S_{ij}\ge0\), this follows from \(\eta\le1\). If it is
negative, it follows from \(|S_{ij}|\le D\).
Thus \(\mathcal E_Q\le2\mathcal E\), and the sum of those
bounds over disjoint protected rectangles also costs at
most \(2\mathcal E\). The proof of (NCW2) bounds the full
residual, before applying it to the spectator cut, by
\[
 \mathcal E/h\le80\ell_0,\qquad
 \ell_0=\sqrt{\gamma_2(A\ne T)}
                   +h\sqrt{8\log(1/h)}.
\]
Consequently the aggregate lost arclength in these corridors
is bounded by \(320\max C_{M,g}\,\ell_0\).
The corridor need not already be binary.

For a corridor measured relative to a proposed common apex
\(p\), if \(a>0\) and \(W_0/a\le .03\), any retained or
interpolated graph in (AT1) is radial about \(p\). In fact
if \(s=(t^2+u^2)^{1/2}\) and \(\theta=\arctan(u/t)\),
then \(ds/dt=(t+uu')/s>0\) and
\[
     |s\,d\theta/ds|
          =\left|\frac{u'-u/t}{1+u'u/t}\right|<.19 .
\]
These satisfy the angle and slope allowances of (ARL6).
If suitable protected corridors connect to the three known
exterior tails and use the same proposed apex, choose kept
sections in the overlap for the splice. Complete each
inner graph by its straight radial segment from \(p\) to
the first kept section. Charge the corresponding inner
length separately, at most
\(\sqrt{1+.03^2}(a+|[a,b]\setminus G|)\) per arm.
The three straight completions and the corridors must stay
in disjoint angular sectors, as does each arm with angle
bounded by .03 about a reference direction. Both the actual
and the auxiliary partition have the same phase labeling
outside the compact splice region by the tail hypothesis.
Then (ARL6) applies with the sum of the retained-trace
loss bounds and the charged core lengths, provided its
smallness hypotheses hold. This counts arbitrary interior
cycles and their possibly many penetrations as one aggregate
loss.

What remains for a numerical exclusion is establishing
the pure lateral strips, overlap sections, signed budget
and a usable \(g\) for an arbitrary contact at the target
correlation. The constants above prove an explicit
conditional comparison and the near-one asymptotic loss
when these entries are supplied. They do not predict a
usable cutoff in the middle range.

## A scale-free graph selection from weighted perimeter

The packing proof can be replaced when a bound on total bad
arclength is available. Let \(A\) have a finite regular
interface network and pure lateral sides in \(Q\), with
\(0\le W_0<W\). Assign every spectator arc to the bad set,
and every \(i/j\) arc portion whose inward normal into \(i\)
makes angle at least \(\alpha=\arctan(1/8)\) with \(-n\).
Let \(L_{\rm bad}\) be the total Euclidean arclength of these
portions. For actual maximizers the analytic stratification
in (G20) yields finitely many bad and good portions on each
closed rectangle, upon refining by this analytic normal test.
Allow isolated bad vertices, of zero length, in this
classification. For each \(\varepsilon>0\) with
\(120L_{\rm bad}+\varepsilon<b-a\), the conclusion of (AT1)
holds with
\[
  |[a,b]\setminus G|\le120L_{\rm bad}+\varepsilon,\qquad
  \mathcal H^1(\{(t,u(t)):t\notin G\})\le240L_{\rm bad}+2\varepsilon.
                                                               \tag{AT4}
\]
The \(\varepsilon\) is unnecessary if there are no isolated
bad vertices.
There is no gradient lower bound or noise-scale margin in
this version.

Take the connected components of the closed bad-edge subgraph
as the \(K_j\). Every component's diameter is at most its
arclength. Any isolated point has zero diameter and its
longitudinal projection can be discarded separately at zero
length, or with an arbitrarily small open margin. Good arcs
are oriented as the boundary of phase \(i\). At each vertex,
the oriented boundary of phase \(i\) has zero net incidence,
by going once around that vertex and counting changes of
\(1_{A_i}\). Summing those incidences over a bad component
cancels edges internal to it, including its \(i/k\) edges.
The remaining ports are \(i/j\) and their incoming/outgoing
numbers agree. Bad components do not touch the longitudinal
endpoint cuts chosen outside their projections or the pure
lateral sides. This gives exactly the contracted graph and
(AT3). A component with positive diameter has projection
covered by the maximal superlevel already, since an open
interval containing the projection can have length arbitrarily
close to its projection length, which is at most its diameter.
The weak bound \(120\nu(\mathbb R)\le120 L_{\rm bad}\)
and the same interpolation prove (AT4). Cover the finitely
many isolated bad projections with open intervals of total
length less than \(\varepsilon\).

### A calibration that pays for all bad arclength

Let \(T\) be a centered labeled regular simplex and \(A\) a
right contact at \(r\). Set
\(B_i=-r^{-1}\nabla T_r1_{T_i}\), \(F_{ij}=B_i-B_j\).
On any compact segment of the open reference \(i/j\) ray,
with positive outward tangent coordinate, reflection interchanges
\(i,j\) and fixes \(k\). Hence \(F_{ij}\) points in direction
\(n\), \(B_k\) is tangential and \(B_i+B_j=-B_k\). Moreover
\(B_k\) is nonzero there. In ray coordinates \(T_k\) is
\(\{t\le-|y|/\sqrt3\}\), so integration first in the
tangential Gaussian coordinate shows that its probability
has strictly negative derivative in the observed tangential
position. It follows that
\[
  |F_{ik}|=|F_{jk}|
      =\sqrt{|F_{ij}|^2/4+9|B_k|^2/4}>|F_{ij}|/2
\]
on the ray. Both strict inequalities persist on some bounded
open tube \(U\) of the compact segment, disjoint from the other
reference rays. Shrink \(U\) so that also
\(\angle(F_{ij},n)<\alpha/2\) there. The shrinking can be
done uniformly on a compact interior correlation band by
continuity and strictness on the compact segment and band.
The quantitative usefulness of these tube widths and gaps is
not asserted.

Suppose \(Q\) is compactly contained in \(U\). Choose a smooth
cutoff \(\chi\) supported in \(U\), \(0\le\chi\le1\), equal to
one on \(Q\), and set
\[
 C_i=B_i,\qquad C_j=B_j,\qquad
 C_k=(1-\chi)B_k+\chi(B_i+B_j)/2 .
\]
Then \(|C_\ell-C_m|\le |F_{\ell m}|\) for every edge.
For the spectator edges the two endpoints of the convex
interpolation have respective lengths \(|F_{\ell k}|\)
and \(|F_{ij}|/2\). On \(Q\) the slack for spectator edges
is at least
\[
 \eta_{\rm sp}=\inf_Q
       \big(\min(|F_{ik}|,|F_{jk}|)-|F_{ij}|/2\big)>0 .
\]
For a tilted \(i/j\) arc the outward normal from \(i\)
makes angle at least \(\alpha/2\) with \(F_{ij}\). Its
slack is at least
\[
 \eta_{\rm tilt}
     =\inf_Q|F_{ij}|\,(1-\cos(\alpha/2))>0 .
\]
The modification agrees with the reference normal trace on
every reference edge: the only changed label \(k\) is not
present on the reference edge inside \(U\).

Use \(N_e^A\) outward from the first label, as in (WC1).
Gaussian divergence of the fields and (WC3) give
\[
 \begin{split}
 \sum_e\int_{\Sigma_e(A)}
          [|F_e|-(C_i-C_j)\cdot N_e^A]\,d\nu_e
  &= W_r(A;T)-\sum_i\int f_i^A\operatorname{div}_\gamma C_i\,d\gamma_2\\
  &\le \sum_i\int(f_i^T-f_i^A)
                                 \operatorname{div}_\gamma C_i\,d\gamma_2 .
 \end{split}                                                    \tag{AT5}
\]
The inequality uses \(W_r(A;T)\le S'_r(T)\) at a right contact,
and the reference trace identity
\(\sum_i\int f_i^T\operatorname{div}_\gamma C_i\,d\gamma_2=S'_r(T)\).
The fields are bounded, with bounded derivatives for fixed
\(r\), so Gaussian cutoff justifies integration by parts.
The integrand on the left is everywhere nonnegative.
The sum of its contributions on all bad edges in \(Q\)
is bounded below by
\[
    \inf_Q\phi_2\,\min(\eta_{\rm sp},\eta_{\rm tilt})\, L_{\rm bad}.
\]
Thus (AT5) and (AT4) charge every projected interruption
of the retained graph through one signed volume test.
They require the actual pure lateral phases and a protected
reference tube. Disjoint reference tubes can use disjoint
cutoffs in the same vector field. In particular (AT5) need
not be applied separately once per cycle or per tube.

### Replace pure lateral phases by an area budget

For graph selection in (AT4), no pointwise clearing at the
actual corridor sides is needed. Let \(Q=[a,b]\times[-W,W]\),
and let \(L_{\rm bad}\) be the actual bad arclength counted
there as in (AT4). Define its side mismatch area by
\[
 m_{\rm side}
 =\int_{[a,b]\times[-W,-W/2]}1_{\{A\ne i\}}\,dt\,dy
  +\int_{[a,b]\times[W/2,W]}1_{\{A\ne j\}}\,dt\,dy .
\]
Then every occurrence of \(L_{\rm bad}\) in (AT4) can be
replaced by
\[
               L_{\rm bad}+\frac{2}{W}m_{\rm side} ,
                                                               \tag{AT6}
\]
with an arbitrary positive additive allowance in the discarded
lengths. The graph takes values in \([-W,W]\), and every
retained crossing is genuine for the original partition, with
its proper pair traces. Section agreement is asserted only
between the selected side cuts.

In fact choose levels \(y_-\in(-W,-W/2)\) and
\(y_+\in(W/2,W)\). Fubini gives choices where the total
wrong-label length on these two levels is arbitrarily close
from above to \(2m_{\rm side}/W\). Choose the regular levels
among these choices. Standard one-dimensional Sard on each
analytic arc and the finite vertex set exclude only a
zero-measure set of levels. The original boundary intersects
each resulting line transversely at finitely many points,
and the two lines have well-defined phase traces from the
inside except at these points. Use the original partition
between the two levels, force label \(i\) below and label
\(j\) above. This step is only a network construction, and
has no mass or maximality requirement. Declare all seams on
\(y=y_-,y_+\) and their endpoints bad, along with the actual
bad arcs retained between the levels. The seam arclength
equals the sum of the wrong-label lengths on the levels.
All remaining good arcs are genuine regular \(i/j\) arcs of
the original partition at the required slope and orientation.
The phase-incidence argument proving (AT4) applies equally
to the new seam junctions and corners, since it only uses
the zero boundary of the phase indicator current. Pure
side regions now hold for the auxiliary network, so every
retained crossing is off the seams and agrees with the
original pair traces. This proves (AT6) after absorbing the
arbitrarily small selection slack into its positive allowance.

If the lower and upper side bands lie respectively in \(T_i\)
and \(T_j\), as for a transversely centered rectangle in a
protected reference tube, then \(m_{\rm side}\le \gamma_2((A\ne T)\cap
Q)/\inf_Q\phi_2\). For a right contact, combining (AT5)
and (AT6) supplies an auxiliary graph without assuming
either pointwise phase clearing or a lower bound for the
actual score gradient. An exterior splice and the core
length in (ARL6) still have to be supplied and the total
lost arclength must enter that theorem's local basin.

### Quadratic payment with a clean launch ramp

The linear signed test in (AT5) has a second-order alternative.
For an actual maximizer \(A\), put \(f=1_A-1_T\) componentwise
and \(Q'_r(f)=\sum_{m\ge1}m r^{m-1}W_m(f)\).
The normal tensor kernel identity and (WC1) imply
\[
  W_r(A;T)-\sum_i\int f_i^A\operatorname{div}_\gamma B_i\,d\gamma_2
    \le \frac12Q'_r(f).
\]
Indeed the second term is the smoothed normal tensor cross
pairing. The first is at most \(\sqrt{S'_r(A)S'_r(T)}\),
which is at most half the sum of those two squared norms.
Their squared normal tensor difference is \(Q'_r(f)\).
This needs actual maximality but no contact slope condition.

Consequently, for the modified field of (AT5),
\[
 \sum_e\int_{\Sigma_e(A)}
          [|F_e|-(C_i-C_j)\cdot N_e^A]\,d\nu_e
 \le \frac12Q'_r(f)+
             \frac32\int_{A_k}\operatorname{div}_\gamma(\chi B_k)
                                                      \,d\gamma_2 .
                                                               \tag{AT7}
\]
Choose the compact cutoff \(\chi(t,y)=\theta(t)\psi(y)\)
supported in a protected tube at positive \(t\), where
\(\psi\) is nonincreasing as \(|y|\) increases, and
\(\theta'\le0\) except on an inner launch interval.
The functions \(U_k^T(t,y)\) are strictly decreasing in \(t\)
and nonincreasing in \(|y|\).
For the latter assertion, integrate first in the tangential
coordinate. The conditional integrand is an even function of
the normal coordinate which decreases with its absolute value.
The Gaussian convolution preserves this property, by its
layer-cake representation by centered intervals.
Thus \(\nabla\chi\cdot B_k\le0\) off the launch interval.

The dilation parameter of the conditional Gaussian for the
conical label \(T_k\) is \(r/\sqrt{1-r^2}\), which increases in
\(r\). Since \(t>0\), monotonicity in \(t\) and \(|y|\) implies
\(\partial_r U_k^T(t,y)<0\) there. The OU equation gives
\(\operatorname{div}_\gamma B_k=\partial_r U_k^T\).
In particular
\[
  \operatorname{div}_\gamma(\chi B_k)
       \le (\theta')_+\psi(e_t\cdot B_k),
\]
where \(e_t\) is the longitudinal unit vector. The last term
in (AT7) is bounded by the supremum of this expression times
\(3/2\) and the spectator mass in the launch ramp.
If the ramp has no spectator, the entire bad arclength
weighted by the slack constants of (AT5) is paid by
\(Q'_r(f)/2\). The payment is genuinely quadratic in
\(\gamma_2(A\ne T)\) on compact correlation bands when the
mismatch is confined to a fixed bounded set, since the
derivative Mehler kernel is then bounded on its product.
For arbitrary support, the
[quantitative transfer bound (TQ2)](THREE_CELL_MAXIMIZER_TAGGED_SURFACE_COMPACTNESS.md#quantitative-transfer-of-calibrated-interface-measures)
gives the corresponding superlinear bound. The ramp-clearing and
side-seam terms are separate and have not been made
quadratic by this argument.

## Clearing an aggregate spectator defect by a relative comparison

The quadratic comparison can compare with a partition formed
from the actual candidate, rather than with the simplex.
This removes dependence on the global simplex mismatch in
its right side. Fix a rectangle \(Q=[a,b]\times[-W,W]\),
and let \(A\) be an actual ordinary balanced maximizer.
Write \(E=A_k\cap Q\), \(m=\gamma_2(E)\), and let \(B\)
recolor all of \(E\) from \(k\) to \(i\), with no other
changes. It is an ordinary finite-perimeter partition.
It need not be balanced or stationary. Set
\[
  B_\ell^\natural=-r^{-1}\nabla T_r1_{B_\ell},\qquad
  F_{\ell m}^B=B_\ell^\natural-B_m^\natural .
\]
Let \(\chi\) be a compact smooth cutoff in a protected
region, \(0\le\chi\le1\), equal to one on \(Q\).
Assume on its support
\[
 \min\{|F_{ik}^B|,|F_{jk}^B|\}
                      \ge |F_{ij}^B|/2
\]
and assume the gap is at least \(\eta>0\) on \(Q\).
Assume \(A_k\) is absent at the two lateral sides of \(Q\),
for example in open strips just inside those sides.
Define
\[
   R_{\chi,B}=\frac32\int_{A_k}
               [\operatorname{div}_\gamma(\chi B_k^\natural)]_+
                       \,d\gamma_2,\qquad
   \mathcal K_{r,Q}=\sup_{Q\times Q}|\partial_r M_r|,
\]
and use \(\phi_{\min}=\inf_Q\phi_2\),
\(\phi_{\max}=\sup_Q\phi_2\).
Then
\[
 \frac{\eta\phi_{\min}}{W\phi_{\max}}\,m
                      \le \mathcal K_{r,Q}\,m^2+R_{\chi,B}.
                                                               \tag{AT8}
\]
In particular when \(R_{\chi,B}=0\), the actual spectator
is either absent from the whole rectangle or has mass at
least \(\eta\phi_{\min}/(\mathcal K_{r,Q}W\phi_{\max})\).
When \(m<\eta\phi_{\min}/(2\mathcal K_{r,Q}W\phi_{\max})\),
the total mass is at most
\(2W\phi_{\max}R_{\chi,B}/(\eta\phi_{\min})\).
These estimates do not require the spectator to be connected,
or the other phases to be graphs.

To prove this, use \(C_i=B_i^\natural\),
\(C_j=B_j^\natural\) and
\[
   C_k=B_k^\natural-\tfrac32\chi B_k^\natural
       =(1-\chi)B_k^\natural+\chi(B_i^\natural+B_j^\natural)/2 .
\]
The analog of (AT7) for this \(B\) holds verbatim.
The normal tensor identity and (WC1) for \(A\) give
\(W_r(A;B)-\langle M_A,M_B\rangle\le Q'_r(1_A-1_B)/2\),
where \(W_r(A;B)=\sum_e\int |F_e^B|\,d\nu_e^A\).
No equation for \(B\) is used. Because the only indicator
changes are one gain and one loss of \(1_E\),
\[
 \frac12Q'_r(1_A-1_B)
   =\iint_{E\times E}\partial_r M_r(x,y)\,
                              d\gamma_2(x)d\gamma_2(y)
   \le \mathcal K_{r,Q}\,m^2 .
\]
The left side of the modified (AT7) pays at least
\(\eta\phi_{\min}L_k\), where \(L_k\) is the Euclidean
arclength of all spectator interfaces in \(Q\).
For almost every \(t\), a nonempty spectator section has
at least two spectator endpoints because both ends of the
section are clear. Its one-dimensional length is at most
\(2W\), hence at most \(W\) times the number of such
endpoints. Coarea on the regular interface network bounds
the integral of that count by \(L_k\), giving
\(m\le W\phi_{\max}L_k\) and (AT8).

The comparison inputs for \(B\) can be checked using scores
of \(A\) or any fitted ordinary reference partition.
For instance the change in \(B_k^\natural\) between \(A\)
and \(B\) is bounded by
\[
    \frac{m}{r}\sup_{\operatorname{supp}\chi\times Q}
                                    |\nabla_x M_r(x,y)| ,
\]
and the change in its Gaussian divergence is bounded by
\(m\sup_{\operatorname{supp}\chi\times Q}|\partial_r M_r|\).
The same estimates hold for the changed label \(i\), and
label \(j\) is unchanged. If the spectator is absent where
the transverse cutoff varies or the longitudinal cutoff
increases, then \(R_{\chi,B}=0\) follows from
\(B_k^\natural\cdot e_t\ge0\) and
\(\operatorname{div}_\gamma B_k^\natural\le0\) on the
remaining cutoff region. These are robust inequalities
in the positive-\(t\) tube of the corresponding simplex
ray, with strictly signed margins on compact sets.
Alternatively the displayed \(R_{\chi,B}\) keeps the
contamination of the launch taper rather than assuming
it vanishes. This is a relative local clearing criterion,
not a proof of favorable score margins or clear tapers
for arbitrary middle-correlation right contacts.
