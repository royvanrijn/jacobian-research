# Closing jump strands and comparing two trivalent junctions

Let \(A\) be a balanced planar Gaussian three-cell global maximizer,
\(T\) the centered regular tripod and
\[
 \delta=1-r,\quad h=\sqrt{1-r^2},\quad b=h/\sqrt r,\quad
 f=\phi(0),\quad \rho(x)=f^2 e^{-|x|^2/2},\quad
 \beta=\delta/(2(1+r)),\quad P_*=3f/2 .
\]
Here \(\phi,\Phi\) are the standard normal density and distribution
function and \(\rho\) is the planar density. Lengths are physical
unless divided by \(b\). Write \(P(C)=\int_C\rho\,dl\).
Use the actual jump graph and continue each pair tag through
four-valent contacts as in [MCL1](THREE_CELL_MIDPOINT_CYCLES.md).
Count one-sided cusps as trivalent. No restriction on tangencies,
other binary curves, or the number of strict winner components is
needed.

**JSC1 (two vertices).** Suppose \(S'_r(A)\le S'_r(T)\) at fixed
cells, as at a right contact.

* For \(.999\le r<1\), if there are exactly two trivalent vertices
  in \(B_{4.2}\), every continued strand \(C\) joining them has
  \(P(C\cap B_4)>.108\), in particular length **greater than .678**.
  Their distance exceeds .226 if their cyclic signs are opposite,
  as they must be when joined. The strand may leave the disk.
* For \(8.82\cdot10^{-16}\le\delta\le5\cdot10^{-6}\), if there
  are exactly two trivalent vertices in \(B_{19}\), **at least
  two distinct strands join them inside \(B_{19}\)**. Their
  distance exceeds .263 and every joining strand has
  \(P(C\cap B_4)>.126\), hence length greater than .79.
  In particular the configuration with one bridge and four exits
  is excluded at every bridge length on this band.

The second assertion strengthens [TVS2](THREE_CELL_TRIVALENT_SEPARATION.md)
in the exactly-two case. The first estimate also applies if a larger centered disk
contains just two trivalent vertices and they are joined. At the smaller noise widths
the remaining two-vertex cases have a cycle through both vertices.
The estimates do not exclude arbitrary long lenses, three long
joining strands or a third vertex in the counting disk.

There are two uses of integer jumps. For a local selection the
boundary term is a score flux along artificial closing curves.
For the whole graph in a disk one can instead close all three
tags by the **same** correction. Differences of the potentials
retain the actual cell masses. Binary isoperimetry then costs
nearly \(2\phi(\Phi^{-1}(1/3))\), while the midpoint interaction
allows only about \(3f/2\). For a long bridge we use that gap
to bound the cost of changing the coloring at one end and then
apply the displaced tripod comparison at the other.

## Local closure with cut ends

**JSC2.** In [TVS3](THREE_CELL_TRIVALENT_SEPARATION.md#a-compact-selection-of-strands)
allow finitely many cuts at regular points, keeping all incidences
at selected trivalent vertices and both halves of each selected
tag at a four-valent contact. Suppose the selected arcs lie in
\(\overline B_R\) with diameter at most \(Db\). In this section
measure all lengths in units of \(b\). Let \(l_{ij}\) be the length
of tag \(ij\), \(P_i=l_{ij}+l_{ik}\) for the other two labels \(j,k\).
For each label close its signed ends in opposite pairs by segments
of total length \(C_i\). Then at any \(0<r<1\)
\[
 e^{-D^2/2-\beta R^2}
 \sum_i[3P_i^2+(l_{ij}-l_{ik})^2]
 \le {4r\over \exp(1)}\sum_i(P_i+C_i)^2
                  +8\pi\sqrt r\, f\sum_i C_i .                \tag{1}
\]
With \(n\) cut ends, \(\sum_i C_i\le nD\) is always available.
Minimizing the matching lengths can be much cheaper.

Indeed give each scalar jump the sign of the actual change of
\(1_{A_i}\). Rotate its signed normal by a fixed right angle to
orient the arc. At each uncut vertex the incoming and outgoing
counts agree by cancellation, so positive and negative ends
are equinumerous. Each retained cut end contributes two scalar ends.
After closure take integer winding numbers, zero in the exterior,
as in TVS3. Choose the sign so the distributional derivative on
the real arcs is that of the indicator. Closures may overlap,
with multiplicity added algebraically. The scalar potentials
\(F_i\) need not sum to zero. The level-set argument of TVS3 gives
\(\int |F_i|\le b^2(P_i+C_i)^2/(4\pi)\) in physical area.

Put \(U_i=T_r1_{A_i}\), \(a=|\nabla(U_i-U_j)|\) on tag \(ij\).
In \(-\sum_i\int F_i\Delta U_i\) the real arcs contribute
\(\int a\,dl\) in physical length. The absolute closing flux
is at most \(\sqrt r f\sum_i C_i\), since a directional derivative
of \(U_i\) is bounded by \(rf/h\) by integrating the positive
half of a normal coordinate. Use
\(|\Delta U_i|\le 2r^2/(\exp(1)h^2)\) as in TVS3.
In the reverse direction, the constant test of
[JA6](THREE_CELL_JUNCTION_ARCLENGTH.md#two-arms-from-the-same-small-region)
toward label \(i\) gives
\[
 \int_{\text{real tags at }i} a\,dl\ge
 f^2e^{-D^2/2-\beta R^2}(P_i^2+l_{ij}^2+l_{ik}^2).
\]
Here the incidence product is one plus the equal-tag indicator.
Only the rescaling of the extra-coordinate form in JA6 is used.
It holds for every \(0<r<1\) and does not require long arms.
Sum over \(i\), counting the real flux twice, and multiply the
resulting bounds on \(\int a\,dl\) by \(8\pi\) to obtain (1).

A useful test independent of the other exits concerns just one
real strand of length \(s\) and endpoint distance \(d\), still
in units of \(b\). Write \(L=s+d\). One has
\[
 e^{-\beta R^2}\left[L e^{-L^2/(8\pi^2)}-d\right]_+^2
             \le r L^2/\exp(1)+2\pi\sqrt r\,f d .             \tag{2}
\]
Indeed replace the diameter estimate in JA6 by the actual
quadratic form with kernel \(e^{-|x-y|^2/2}\) in scaled coordinates.
Its square root is a seminorm on measures by Gaussian convolution.
The chord has norm at most \(d\). On the closed curve the mean
squared distance of two uniform arclength points is at most
\(2(L/(2\pi))^2\) by periodic Wirtinger applied to the two
coordinates about their means. Jensen and the triangle inequality
give the bracket in (2). The upper bound is the same flux
estimate with two scalar closures. At trivalent endpoints first
trim to regular cuts and pass to the limit by continuity.

For example, (2) excludes \(d\le .4,\ 2.4\le L\le5\) whenever
\(e^{\beta R^2}\le1.00047\), with no hypothesis on other junctions
or on the slope. On that interval \(e^{-L^2/(8\pi^2)}\) is concave
and
\[
 .4/L+\sqrt{1.00047}\sqrt{1/\exp(1)+.8\pi f/L^2}
\]
is convex (use the Euclidean norm of a constant and a multiple
of \(1/L\)). The former exceeds the latter at both endpoints,
by more than .019 at 2.4 and .008 at 5, contradicting (2).

## A common correction for all three tags

**JSC3.** Orient tags cyclically \(12,23,31\). Crossing tag
\(i,i+1\) from \(i\) to \(i+1\) gives scalar increment \(+1\)
on this tag. Around a small positive circle about a trivalent
vertex all three net increments are identical, either \(+1\)
or \(-1\). This is its cyclic sign. At a four-valent contact
each tag gives zero. The two ends of a continued finite strand
have opposite signs, since the incident tag has consistent sides.

In \(B_4\) prescribe any common system of oriented correction
arcs with integer multiplicities whose increments cancel these
signs at all the trivalent vertices in the disk and balance
elsewhere in the interior. Ends on the circle are free. Use finite
systems of compact arcs analytic up to their endpoints, allowing
subdivision and coincident subarcs. Delete
from each tag all complete binary loops of length \(<8h\) meeting
the disk, including those crossing its boundary. They have zero
endpoint charges. Write \(P_0\) for the remaining original Gaussian
length in \(B_4\), and \(P_0+C\) for the sum of the three corrected
variations there, **after** cancellation. Let \(N\) count trivalent
vertices in \(B_{4.2}\), and put \(a_h=1-.00007-4.42h^2\).
Then for \(.999\le r<1\) and \(S'_r(A)\le S'_r(T)\),
\[
 \boxed{\qquad
 C>.7262-\frac{P_*+(.191N-.073)h}{a_h}.
 \qquad}                                                       \tag{3}
\]
In particular no bound on the number of transverse cuts at the
circle is needed. A correction network of Gaussian length \(M\),
counting absolute multiplicities, has \(C\le3M\). On a real
strand used once in reverse the cost is only its length, because
one tag cancels and two acquire a jump. These rules also allow
many paired junctions in (3).

### Integer means on a disk

For a centered disk \(B_R\) of mass \(m\), let
\(\mu=\gamma|_{B_R}/m\), where \(\gamma\) is standard Gaussian
measure. The perimeter **inside** this disk with density \(\rho/m\)
is at least \(I(\mu(E))\) for a set \(E\), where
\(I(z)=\phi(\Phi^{-1}(z))\), extended by zero at the ends.
We need this only for boundaries made of finitely many regular
arcs. Indeed the radial transport of \(\gamma\) to \(\mu\)
sends radius \(s\) to
\[
 t(s)=\sqrt{-2\log(1-m+m e^{-s^2/2})}.
\]
It is increasing, with \(t(s)/s\le1\) decreasing by concavity
of \(-\log(1-m+m e^{-u})\) in \(u\). Thus both singular values
are at most one. Under pullback, the Gaussian perimeter of a
smooth arc is its \(\mu\)-length integrated with the factor
\(|DT^\top n|\le1\) for target normal \(n\) and transport map
\(T\), by the area and length Jacobians. Exhaust the open disk,
so no artificial circle is charged. Apply the binary case of
[Milman–Neeman, Theorem 1.1](https://arxiv.org/abs/1805.10961)
to the inverse image in dimension two. This use of the theorem
only compares perimeters at prescribed masses.

Consequently any bounded integer potential \(F\) formed by these
arcs has
\[
   \int_{B_R} \rho\,d|DF| \ \ge\ m I(\{\mathbb E_\mu F\}),       \tag{4}
\]
where braces mean fractional part. Subtract the minimum and sum
the binary bounds over positive integer levels, counting jumps
with absolute multiplicity. For \(x,y\in[0,1]\) concavity gives
\(I(x)+I(y)\ge I(x+y)\) if \(x+y\le1\). Reflection about \(1/2\)
gives the same bound modulo one when \(x+y>1\).

Return to \(R=4\), \(\eta=1-m=e^{-8}\). The corrected increments
define integer potentials \(F_i\) for the tags \(i,i+1\) by
path integration inside this simply connected disk, exactly as
in TVS3. Before deleting loops,
\(F_{i-1}-F_i=1_{A_i}+\text{integer constant}\) almost everywhere,
since the common corrections disappear from each difference.
Deleting a loop subtracts a signed unit on its Jordan interior
in the corresponding potential. This description counts nested
interiors separately. If \(E_0\) is the sum of their full Gaussian
masses, the successive mean differences modulo one thus have
representatives \(w_i\) summing to one with
\(mw_i\ge1/3-\eta-E_0\).
If this lower bound is positive the three means modulo one
are spaced by those three gaps. Rotating all means by a common
constant, the sum of the three profiles is concave between
successive crossings of zero. Its minimum is attained with
one mean integral and is the sum of \(I\) at two of the gaps.
Both gaps and their complements are at least the displayed
lower bound divided by \(m\). By (4) and the chord of \(I\)
from zero to \(1/3\), we have
\[
       P_0+C\ge 2 I(1/3)(1-3\eta-3E_0)
                         > .7262-2.4 E_0 .                    \tag{5}
\]
The weak inequality holds trivially for a nonpositive right
side. The strict estimate uses \(I(1/3)>.3635\) and \(f<.4\).

### The midpoint budget on the original curves

Write \(\mathcal J=h\mathcal E_r(A)/(2f)\) as in MJ2, using
[the unoriented interaction OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#an-unoriented-surface-bound-from-stability).
The slope comparison and [MJ2](THREE_CELL_MIDPOINT_JUNCTION_COMPARISON.md#the-link-cost-and-the-different-arm-interaction)
give
\[
 \mathcal J\le hS'_r(T)/(2f)
       =P_*-\frac{\delta}{\pi^2hf}(M_0-X_0)<P_*-.073h ,
\]
using \(M_0-X_0>.575\). We use the midpoint diagonal before
moving the curves, as in [NI1](THREE_CELL_NETWORK_INTERACTIONS.md#a-row-estimate-using-both-incident-cells).
On a retained strand take ordered pairs at signed arclength
difference \(hz\), \(|z|\le4\), with at least one member in
\(B_4\). Both points lie in \(B_{4.2}\). The two directions
on a retained loop do not duplicate any positive measure of
pairs. The same-tag density per first arclength and \(dz\) is
\[
 f\sqrt{\rho(x)\rho(y)}
 \exp\left(-\frac{r|x-y|^2}{2h^2}
       -\frac{\delta^2(|x|^2+|y|^2)}{4h^2}\right).
\]
For \(|x|,|y|\le R\) this dominates
\[
 \phi(z)\frac{\rho(x)+\rho(y)}2
 \left[1-\frac{R^2h^2}{2(1+r)^2}-\frac{R^2h^2z^2}{8}\right] .   \tag{6}
\]
Indeed \(|x-y|\le h|z|\) and the ratio of the arithmetic to
geometric means is \(\cosh((|x|^2-|y|^2)/4)\le e^{R^2h^2z^2/8}\).
By symmetry use just \(\rho(x)\) and restrict \(x\) to the disk.
The bracket is positive here. A full row integrates to at least
\(a_h\) by the unit second moment and \(2\bar\Phi(4)<.00007\),
where \(\bar\Phi=1-\Phi\). Each missing end costs at most
\(hf^2\int_0^\infty\bar\Phi(s)\,ds=hf^3\), even if both ends
of an edge are within reach. Only the \(3N\) real ends can cost
anything.

Let \(J_s\) be the sum of the entire self-interactions in
\(\mathcal J\) of the deleted loops. For a loop of length \(l<8h\)
the diameter of its convex hull is at most \(l/2<4h\), so the
ratio of largest to smallest density there is at most
\(e^{4.2\cdot4h}<2.13\). Keeping \(|z|\le\min(1,l/(2h))\)
in (6) gives at least \(.2\min(2,l/h)\) times its Gaussian
length. Its area is at most \(l^2/(4\pi)\), so its Gaussian
interior mass is at most \(4h\) times this self-interaction
(use \(l/h\le8\)). Thus
\[
 \mathcal J\ge a_h P_0-.191Nh+J_s,\qquad
                2.4 E_0\le9.6 h J_s\le J_s .
\]
This proves (3) by (5), since \(a_h\le1\).

For \(N\le2\), the right side of (3) exceeds .108, and exceeds
.126 for \(\delta\le5\cdot10^{-6}\). Take any opposite pair
accounting for all trivalent vertices of \(B_4\), allowing one
or both of the pair outside the disk. Restrict their correcting
chord to the disk to get \(C\le3 f^2 |p-q|\), or use a joining
strand in reverse to get \(C=P(C_{\rm strand}\cap B_4)\).
This proves all the metric assertions of JSC1. In particular
the cost of an artificial closure and the missing midpoint ends
are compared in the same perimeter units.

## The mass cost of modifying one star

**JSC4.** For any planar three-cell partition of Gaussian mass
vector \(m\), let \(q=|m-(1,1,1)/3|\). Its Gaussian perimeter
counted once satisfies
\[
                       P\ge P_*-1.55q^2 .                    \tag{7}
\]
The smaller coefficient than in MJ (7) lets us charge a change in
the initial coloring.

For \(q\ge.30\), half the sum of the binary bounds gives
\(P\ge4f/3-2fq^2\), which suffices. Indeed \(I(z)\ge4fz(1-z)\).
On \((0,1/2)\) the second derivative of the difference,
\(8f-1/I(z)\), increases through zero. The difference vanishes
at both ends, with derivative zero at \(1/2\), proving the claim
by symmetry.

For \(q\le.30\) use the minimizing translated tripod at the given
positive masses by [Milman–Neeman, Theorem 1.1](https://arxiv.org/abs/1805.10961).
Take fixed centered score vectors \(v_i\) with pairwise distances
one and cells maximizing \(v_i\cdot(x-p)\). Translation by \(p\)
gives masses \(m(p)\). The normal from \(i\) to \(j\) is
\(n_{ij}=v_j-v_i\). A velocity \(w\) gives flux
\(n_{ij}\cdot w\) times the Gaussian length of this ray, positive
into the mass of \(i\). This mass Jacobian is invertible onto
the centered plane, since pairing the mass derivative with
\((v_i\cdot w)_i\) gives minus a positive sum of squared normal
components for \(w\ne0\). Integrating the same pairing on a line
gives injectivity. Thus one may vary the masses along the straight
segment from balance, using local inverses at each point. The
perimeter differential is
\[
                      dP=\sum_i(v_i\cdot p)\,dm_i .
\]
Indeed differentiating the density along a translated ray gives
the normal term \(-(n_{ij}\cdot p)(n_{ij}\cdot w)\) times its
Gaussian length. The tangential endpoint terms cancel since the
three outward unit tangents sum to zero. The norm of the displayed
mass gradient is \(|p|/\sqrt2\).

To control \(|p|\), write \(p=t e\) for unit \(e\), and let \(z_j\)
be the projections on \(e\) of the three outward unit ray tangents.
The unit coefficient vector \(-\sqrt2(v_i\cdot e)_i\) gives a
component \(g(t)\) of the mass change, with
\[
 g'(t)=\sqrt2 f\sum_j(1-z_j^2)e^{-t^2(1-z_j^2)/2}\Phi(-tz_j)>0.
\]
Use \(\Phi(-u)\ge 1/2-fu-f|u|^3/6\), by integration, and
\[
 \sum(1-z_j^2)=3/2,\quad \sum z_j(1-z_j^2)\le3/4,\quad
                       \sum z_j^2(1-z_j^2)=3/8 ,
\]
by the double and triple angle formulas. Extract \(e^{-t^2/2}\)
before bounding the positive normal probabilities. For
\(0\le t\le1.2\) this gives
\[
 g'(t)\ge{3\over4\sqrt\pi}(1-t^2/2)(1-.4t-.034t^3).
\]
The decreasing polynomial bound has average greater than .253
on this interval (integrate the product). Thus \(g(1.2)>.30\)
and \(q\ge g(t)\ge .253t\) whenever \(q\le.30\). Integrating
the mass gradient gives debit at most \(q^2/(2\sqrt2\cdot.253)\),
proving (7).

## Removing a star with at least two exits

We finish JSC1 on \(8.82\cdot10^{-16}\le\delta\le5\cdot10^{-6}\).
Assume just two trivalent vertices in \(B_{19}\). By
[MCL3](THREE_CELL_MIDPOINT_CYCLES.md#a-finite-disk-suffices)
both lie in \(B_{18.6}\). Indeed in its notation
\[
 U=\sqrt{2\log(10^{12}/\delta^4)}<18.3,\qquad
 T_1=U\sqrt\delta<.042,\qquad U+5T_1<18.6 .
\]
Cut on a generic circle of radius \(R_c\in(18.9,19)\), continuing
by tag through all contacts. The cut graph has \(k\) strands
joining the vertices and \(3-k\) exits to the circle from each,
besides loops and strands between two cut ends. There are no
returns to a single trivalent vertex, since it has only one
incidence of each tag.

Suppose \(k=0\) or \(1\). The sum of the Gaussian lengths of the
joining strand, if present, and all these exits is less than .601.
In fact (6) with \(R=19\) gives a full-row factor above .999,
using the truncated second moment and \(h<.003163\).
Use all first points on these cut strands and pay for both ends
of each. There are six junction ends costing at most \(6hf^3\).
A cut end costs at most \(hf^3 e^{-18^2/2}\) since only its
nearest \(4h\) can contribute. There are at most six such ends
on these strands. The result follows from \(\mathcal J<P_*\).

Call the vertex with smaller summed exit length \(z\), the other
one \(p\), and denote the smaller sum by \(D\) in Gaussian units.
The bound .126 in (3) on the joining strand when present gives
\[
 \begin{array}{c|c|c}
       k & D\text{ at most} & \text{edit at }z\\ \hline
       1 & .238 & \text{erase the longer exit and reverse the shorter}\\
       0 & .301 & \text{erase all three exits}
 \end{array}                                                     \tag{8}
\]
Length comparisons here use \(P\). There is no edit at \(p\).
Each exit contributes at least
\[
       \rho(z)\int_0^{.3}e^{-18.6s-s^2/2}\,ds>.05\rho(z),       \tag{9}
\]
by the first .3 of its arclength. The lower bound follows even
with the quadratic exponent replaced by \(-.045\).

### Initial labels

Number the labels modulo three. On the original graph use the
actual increments \(\pm1\) when crossing each strand. Relative
to outward orientation the three increments at \(z\) coincide.
In the first row of (8) the new increments at \(z\) are opposite
on the two retained strands. In the second row there are none.
Thus the **difference** from the original increments integrates
modulo three on \(B_{R_c}\), giving a correction supported in
variation on the exits at \(z\). This follows by the same circuit
test as for the integer potentials. Its three level sets have total
partition perimeter at most \(D\) in this disk, including at a
contact with an untouched strand. Add a constant so its largest
level is zero. Let \(d_0\) be the Gaussian mass changed inside
the cut. With \(m_c=\gamma(B_{R_c})>.999\), (4) applied to the
largest level yields
\[
               I(d_0/m_c)\le D/m_c.
\]
That level has conditional mass at least \(1/3\), hence more
than \(1/2\) since \(D/m_c<I(1/3)\). In the two rows of (8)
respectively,
\[
                 d_0\le .68D,\qquad d_0\le .80D .               \tag{10}
\]
Indeed \(I(1/6)>.246\), \(I(.24)>.305\), by the normal tails at
.98 and .73. Use monotonicity up to \(1/2\) and concavity from
zero. This argument only changes the auxiliary partition used
for the perimeter bound. All interactions still use the original
tags.

### Saving and additional links

Keep the notation \(P_t,G_t,J,\sigma=\sqrt{(1+r)/2}\) of
[MJ2](THREE_CELL_MIDPOINT_JUNCTION_COMPARISON.md#the-midpoint-curves),
with the truncation \(0\le t\le T_1\) and loop rule of MCL3.
Its \(J\) uses \(|p|/\sqrt{1+r}\) and the constant extensions of
the three \(w_i\) beyond \(U\) in MCL3. The \(b\) of MJ2 is \(1+r\).
The three arms at \(p\) have initial lengths at least \(2T_1\),
by (3) and the distance to the cut. For \(k=1\) use the diagonal
on the joining strand just once, over \(t\le s\le l-t\) for
physical length \(l\). Use its \(p\)-end in the three-arm cross
comparison and complete both it and the reversed exit at \(z\)
with ordinary links from \(z\). The reversed orientation changes
no diagonal. There is no cross comparison at \(z\). For \(k=0\)
there are no links there. Omit erased exits from \(P_t,G_t\).

The discarded exits have their own positive diagonal interaction.
An exit from \(z\) of Gaussian length \(L\) contributes at least
\[
                   .999L-1.04 h\rho(z) .                       \tag{11}
\]
In (6) the weight at arclength \(s\le4h\) from either endpoint
is at most \(e^{76h}\rho(z)\) because the cut point is farther
from zero. The two missing ends thus cost at most
\(2 e^{76h} f h\rho(z)<1.04 h\rho(z)\).
For \(k=1\) the two extra links have total expected scaled length
at most
\[
          2\sigma^{-1}e^{19T_1}\rho(z)\sqrt{\delta/\pi}
                                  < .057 D                    \tag{12}
\]
by (9), since each lies within \(t\) of \(z\) and
\(\phi_\sigma\le\sigma^{-2}\rho\) for the planar densities.
The two links move with the homotopy of MJ (5)–(6). Their
additional swept **standard** Gaussian mass at \(t\le T_1\)
is bounded by \(e^{19T_1}\rho(z)t^2/2\), by integrating the
link Jacobian \(\lambda|\det(y,y')|\le\lambda t\) up to time \(t\).
In the probability norm of MJ, setting this cost to zero past
\(T_1\), it is below \(.0001D\) since \(\mathbb E t^4=3\delta^2/4\).

Let \(c_1=.40,\ c_0=.89\). The saving from (11) minus (12)
is at least \(c_kD\). Indeed for \(k=1\) use
\(.999/2-1.04h/.10-.057>.40\), and for \(k=0\) use
\(.999-3(1.04)h/.15>.89\). All discarded and retained diagonal
domains and the cross square at \(p\) are disjoint up to null
sets. Thus MCL3 gives
\[
 \mathcal J-\frac h{2f}S'_r(T)\ge
 \overline{H+G}+J+c_kD-1.55\overline{q_t^2}-10^{-12}\delta^3 ,
 \qquad H_t=P_t+C_U-P_*+1.55q_t^2 .                            \tag{13}
\]
Here bars denote expectation in \(t\), \(C_U\) is the cutting
circle cost in MCL3, and \(q_t\) is mass distance from balance
in \(\gamma_\sigma\) for the resulting partition \(B_t\).
The truncation error covers \(C_U+1000(1+U)e^{-U^2}\).

For clarity, start the swept strips with the corrected labels,
using reversed increments on the reversed exit. The links keep the
two increments at \(z\) balanced throughout. Cut ends stay outside
\(B_U\) during the motion since \(R_c>U+T_1\). Inside \(B_U\)
erase short loops by signed fillings at the times prescribed by
MCL1. Extend by one label outside this disk and use a constant
partition after \(T_1\). The winding and area arguments in
[MJ1](THREE_CELL_MIDPOINT_JUNCTION_COMPARISON.md#a-partition-carried-by-the-midpoint-curves)
and MCL3 then give scaled perimeter at most \(P_t+C_U\), so
\(H_t\ge0\) by (7). No assertion that the corrected colors
keep the old pair tags is required.

### Paying for the change in masses

Put \(X=\overline{H+G}\). For the mass distance \(\tilde q_t\)
in the original Gaussian, the estimate just before MJ (7)'s
conclusion gives
\[
 |q_t-\tilde q_t|\le36\delta\sqrt{H_t+(12-1.55)q_t^2},
 \qquad .999 q_t\le\tilde q_t+.00018\sqrt{H_t}.
\]
In fact the perimeter plus \(12q_t^2\) is the input there,
so replacing the coefficient in the definition of \(H_t\)
only changes the difference to 12.

Use [the motion bounds of MJ1](THREE_CELL_MIDPOINT_JUNCTION_COMPARISON.md#absorbing-the-mass-errors-at-a-contact).
They need \(P_v\le P_*+H_v\), still true. On this band
\[
 \|D^1\|_2^2\le .0000031 X,\qquad
 \|\min(1/\sqrt3,D^2)\|_2^2
       \le\frac{\sqrt{\pi\delta}}{2\sqrt6\sigma}X\le.00082 X .
\]
The three links at \(p\) cost at most \(\sqrt{.0025J}\) in the
truncated norm by MJ (6). The loop cost in standard Gaussian
measure is at most \(\sqrt{1.4\delta X}\) by the proof of
[MCL2](THREE_CELL_MIDPOINT_CYCLES.md#paying-for-a-loop-by-its-own-turning),
which uses \(P(A)\le1.6\) from the slope and the original loop
lengths. The initial edit (10) and the new link sweep are also
in standard measure. With the same space and time tails and
density ratio as MJ1 this gives
\[
 \begin{split}
 .999\|q_t\|_2\le {}&
 \sqrt2(1.028)\big[(\sqrt{.0000031}+\sqrt{.00082})\sqrt X
                         +\sqrt{.0025J}\big]+.00018\sqrt X\\
 &+\sqrt2\big[\sqrt{1.4\delta X}+d_0+.0001D
                             +2\cdot10^{-7}\delta^{3/2}\big].
 \end{split}
\]
The clipping of \(D^2\) again follows from the universal bound
\(\tilde q_t\le\sqrt{2/3}\). Thus
\[
 \|q_t\|_2\le .05\sqrt X+.074\sqrt J+a_k D
                +3.1\cdot10^{-7}\delta^{3/2},
 \qquad a_1=.965,\quad a_0=1.14 .
\]
By (8), \(.05^2+.074^2+a_k^2D/c_k<.563\) in both cases.
Cauchy–Schwarz against \(X+J+c_kD\), then
\((x+y)^2\le1.1x^2+11y^2\) for the tail, gives
\[
       1.55\overline{q_t^2}\le .961(X+J+c_kD)+2\cdot10^{-12}\delta^3.
\]
By (13) the normalized interaction shortfall is at most
\(3\cdot10^{-12}\delta^3\). A graph with two trivalent vertices
is nonsimplex. Its normalized residual
\(h(S'_r(A)-\mathcal E_r(A))/(2f)\) exceeds
\(2\cdot10^{-10}\delta^3\) by [AW2](THREE_CELL_AFFINE_WITNESS_COST.md),
contradicting the slope. This proves JSC1.

The new numerical margins here are elementary. For instance use
\(3.14159<\pi<3.14160\), the alternating series for \(e^{-s^2/2}\)
through powers 10 and 12 in \(s\) on \([0,1]\) for the normal
density and its integral, and \(\bar\Phi(4)\le\phi(4)/4\).
The comparison is an analytic one. The underlying binary and
three-cell perimeter minima concern prescribed volumes.
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces positive-correlation maximizers to dimension at most two
for three cells. Neither input controls the number of trivalent
vertices of a noise maximizer. The new restriction uses the
fixed-partition slope. With two or three joins there is at most
one exit at each end. The edit in (8) would then have to change
a joining strand or introduce another cut, and the estimate for
the mass changed in (10) is missing.
