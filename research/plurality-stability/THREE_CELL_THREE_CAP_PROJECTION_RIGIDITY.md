# Projection rigidity for three mirrored spectator caps

Let \(A\) be an actual balanced planar Gaussian
noise-stability maximizer at \(0<r<1\) with compact
discrepancy from a centered regular simplex \(T\).
Let \(\tau_\ell=-v_\ell\), where \(v_\ell\) is the
unit center of \(T_\ell\). Assume the discrepancy
consists of three caps. In coordinates \(u,v\)
along and perpendicular to \(\tau_\ell\), cap
\(C_\ell\) has the form
\[
        C_\ell=\{a_\ell<u<b_\ell,\ |v|<w_\ell(u)\}
                         \subset -T_\ell .
\]
Here \(0<a_\ell<b_\ell<\infty\);
each profile is continuous, positive on its interior
interval, and zero at both endpoints. The partition
assigns label \(\ell\) throughout \(C_\ell\) and
agrees with \(T\) elsewhere, up to null sets.
The three opposite reference sectors \(-T_\ell\)
have disjoint interiors and the caps use the
spectator label in their respective sectors.

Fix one pair \(i,j\) and let \(k\) be the remaining
label. Let \(R_k\) be the reflection in the full
reference \(i,j\) line and use the projection
\(t(x)=-2\tau_k\cdot x\). Suppose its unique minimum
on each of the closed caps \(\overline C_i,\overline C_j\)
is attained at the respective axial start
\(a_i\tau_i,a_j\tau_j\). In the local coordinates of
either compared cap this is equivalent to
\[
                   u-\sqrt3\,w_\ell(u)>a_\ell
                    \quad(a_\ell<u\le b_\ell),\quad
                    \ell=i,j.                           \tag{CPR1}
\]
Then this three-cap geometry is impossible for a
nonsimplex compact maximizer. Only the two compared
caps need the projected-minimum condition.
There is no smallness requirement on their Gaussian
masses or a restriction to a correlation endpoint.

## Equality of the two weighted projections

Write \(\sigma^2=1-r^2\),
\(\mu=N(0,\sigma^2I_2)\), and
\(f^P=1_{P_i}-1_{P_j}\) for a partition \(P\).
The full reference \(i,j\) score line of \(A\)
and the zero centered prices give (CD1). In particular
\[
                \int (f^A-f^T)\psi(t(x))\,d\mu(x)=0      \tag{CPR2}
\]
for every bounded continuous \(\psi\).
[Full score lines and weighted slice equality, CD1](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)

On \(C_i\) the scalar defect is
\(q(x)=1-f^T(x)\in\{1,2\}\). The reflection \(R_k\)
takes the opposite sector \(-T_j\) to \(-T_i\)
and reverses \(f^T\). Thus the defect on \(C_j\),
when reflected into \(-T_i\), is \(-q(x)\) on
\(R_k C_j\). On \(C_k\) it is \(-f^T(x)\), which
is odd under \(R_k\) because \(C_k\) is reflection
invariant. Both \(t\) and \(\mu\) are preserved by
\(R_k\). Consequently (CPR2) gives equality of
positive weighted pushforwards,
\[
          t_\#(q\,1_{C_i}\mu)=t_\#(q\,1_{R_k C_j}\mu).  \tag{CPR3}
\]
This uses the common multiplicity \(q\) on the
two compared caps after reflection.

Both caps in (CPR3) now use the axis \(\tau_i\)
and retain their original widths. In coordinates
on that axis, \(t=u\pm\sqrt3 v\), since
\(\tau_i\cdot\tau_k=-1/2\). This proves (CPR1)
and its equivalence to the minimum condition.
The minimum of the support of each weighted
pushforward is its axial start value \(a_\ell\).
Indeed \(q>0\), and the open cap has positive
weighted mass with \(t\) arbitrarily close to
that value, by continuity and interior
positivity of the profile. Thus \(a_i=a_j=a\).

## Identification from the axial germ

The profiles of the compared caps are real analytic
near their initial endpoints. Here this follows
from the actual winner geometry. At an axial
start \(p=a_\ell\tau_\ell\), the other two caps
are absent from a neighborhood because their
closed opposite sectors avoid \(p\). The reference
pair wins on its original sides just backward
of \(p\), while the spectator wins in the
open cap just forward of \(p\). Thus \(p\)
is a genuine triple. The incident pair contrast
vanishes on the full axis and has a nonzero
normal derivative at \(p\) by (G20), with
its reference orientation. The normal
derivatives of each of the two pair-spectator
contrasts weakly point outward toward the
corresponding incident reference label. This
follows because each label wins on its half
of the support slice \(u=a_\ell\) near \(p\).
At least one derivative is strict, because
their outward slopes sum to the nonzero
incident pair slope.
[Nonvanishing pair gradients at genuine triples](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

Let \(h(u)\) be the common pair-minus-spectator
score on that cap's axis. It is analytic, zero
at the initial endpoint and nonpositive on
the cap interval. It does not vanish identically,
by the forward reference tail. At each \(u>a_\ell\)
sufficiently near the endpoint, the two cap-wall
roots have the same distance \(w_\ell(u)\)
from the axis. Along the side with strict
outward slope, the mean value theorem bounds
the width by a fixed constant times \(|h(u)|\).
If the other slope vanished at the endpoint,
its absolute derivative could be made
arbitrarily small throughout a smaller box.
On that side the mean value theorem would
then give \(w_\ell(u)\ge |h(u)|/\zeta\) for
arbitrarily small fixed \(\zeta>0\) and all
nearby \(u\) with \(h(u)<0\). Such \(u\)
exist arbitrarily close to the endpoint.
This contradicts the common width, so both
outward slopes are strict. The regular implicit
root extends the width analytically through
the initial endpoint. This is the local
width argument for the forward exposed cap,
used here with the assumed cap reflection.
[The two reflected half-widths](THREE_CELL_FORWARD_EXPOSED_CAP.md#equality-of-the-two-cap-halves)

If the two analytic width germs at the
common start \(a\) differed, one profile would
strictly exceed the other on a whole right
neighborhood of \(a\). This follows from the
first nonzero term in their difference.
The unique projected minima localize all
contributions to the two pushforwards in a
small window \(a<t<a+\epsilon\) to this axial
neighborhood. Indeed the closed caps are
compact and outside any neighborhood of
their common start the minimum of \(t\) is
strictly greater than \(a\).
The wider cap contains the narrower one
within that window. Moreover, by choosing
\(u>a\) sufficiently close to \(a\) and
\(|v|\) strictly between the two widths,
one obtains an open set of extra cap points
in the same window. Its projection contains
an open interval of \(t\)-values, and on
a smaller open interval the corresponding
longitudinal slices have an extra positive
transverse weighted mass. The common
weight \(q\) is strictly positive. This
contradicts (CPR3) and proves equality of
the two width germs.

## Continuation along the regular cap walls

Set \(B=R_k\pi_{ij}A\), where \(\pi_{ij}\)
interchanges labels \(i,j\). Its cap
\(R_k C_j\) has label \(i\).
For the compared caps, (CPR1) places their
upper graph boundaries strictly inside
\(-T_i\) at every interior value of \(u\)
after reflection. Each upper boundary
therefore separates label \(i\) from the
same reference label on its upper side,
with the other label absent locally.
The actual two-label interfaces are
regular analytic arcs with nonvanishing
pair gradients, by (G20). They are
connected and continuous graphs in \(u\).
No analyticity as a function of \(u\)
away from the start is required.

The pair score contrast for \(B\) vanishes
on the upper arc of \(A\) near the common
start, by the germ equality. Restriction
to the connected regular analytic arc of
\(A\) and analytic continuation give
this equality throughout that arc.
On the common axial interval
\((a,\min(b_i,b_j))\), the set where the
two widths agree is closed by continuity.
It is open by the local implicit description
of the regular interface of \(B\) at a
common point. Hence the widths agree
on the whole common interval. If one
endpoint were smaller, continuity and
vanishing of the shorter profile there
would give a zero in the interior of the
longer positive profile. Thus both
endpoints agree and \(C_i=R_k C_j\).

The third cap is \(R_k\)-invariant by
its own profile description. The two
other caps are exchanged, as are their
recipient labels under \(\pi_{ij}\).
The whole partition is therefore fixed
by \(R_k\pi_{ij}\). In particular
\(A_k\) is reflection invariant across
the reference axis, so the spectator
bisector criterion forces \(A=T\).
This contradicts the nonempty
discrepancy of the three positive caps.
[Spectator bisector rigidity, CD5](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#a-spectator-bisector-forces-the-simplex)


## Finite families of separated caps

The same result holds if each label has a finite family
of caps in its opposite sector, with pairwise disjoint
closed axial intervals for a given label. Require (CPR1)
at the start of every cap in the two compared families.
The caps in the spectator family need only retain their
individual reflection symmetry and profile assumptions.

Indeed (CPR2) now gives
\[
       \sum_\alpha t_\#(q\,1_{C_{i,\alpha}}\mu)
          =\sum_\beta t_\#(q\,1_{R_k C_{j,\beta}}\mu).    \tag{CPR4}
\]
The earliest starts on both sides are equal by positivity.
All other caps have strictly later projected minima, so
a sufficiently small initial projection window sees only
the two earliest caps. The starts have unperturbed reference
geometry just backward of them because the closed axial
intervals are disjoint and the other opposite sectors
avoid those points. Hence the strict slope and analytic
germ argument applies at each start. It identifies the
two earliest width germs, then regular continuation along
the two compared walls identifies their entire caps as
before. Subtract their common projected measure in (CPR4)
and repeat. Neither side can run out first, since each
remaining cap has positive projected mass. All paired
caps therefore reflect across the \(i,j\) line, while
every spectator cap is individually invariant there.
The spectator bisector criterion again forces the simplex.
