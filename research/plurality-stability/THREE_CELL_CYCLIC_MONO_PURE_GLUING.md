# Score gluing between all-equal and cyclic Gaussian rotation orbits

Let \(A\) be an ordinary balanced planar three-cell maximizer at
\(0<r<1\). Encode its labels by \(1,\omega,\omega^2\), with
\(\omega=e^{2\pi i/3}\), and let \(R\) denote physical rotation by
\(120^\circ\). Assume two-equal orbits are absent almost everywhere.
By (OE2), conjugating one pure orientation gives an ordinary
balanced maximizer \(u=u_0+u_+\) consisting only of all-equal orbits
and positive cyclic orbits. The positive orientation means
\(u_+(Rx)=\omega u_+(x)\), and \(u_0(Rx)=u_0(x)\). The two terms
have disjoint supports. Each of the two assignments has zero
Gaussian mean, since the cyclic assignment balances on each orbit
and the entire partition is balanced.
[Finite cyclic orbit exchanges](THREE_CELL_CYCLIC_ORBIT_EXCHANGES.md)

## MP1. Simultaneous exact winner constraints

Let \(B\) denote the centered complex price, in the convention that
label \(i\in\{1,\omega,\omega^2\}\) maximizes
\(\operatorname{Re}(\bar i(a+b))\), where
\[
                        a=T_r u_0-B,\qquad b=T_ru_+ .
\]
Changing only \(u_+\) to \(\zeta u_+\), with \(\zeta^3=1\), is
a physical rotation of the partition. Thus \(a+\zeta b\) gives the
three winner comparisons with the same price. At all-equal
points their three labels are the same \(i\), and at cyclic
points their labels are \(\zeta j\) for the original label \(j\).

On an interface between two all-equal labels, \(b=0\). Indeed
all three phase variants give the same pair tie and the
nontrivial phase terms have zero mean over \(\zeta\). At an
interface between two cyclic labels, \(a=0\); multiply the
pair by the chosen phase and again average all three ties.

On an interface between an all-equal label \(i\) and a cyclic label
\(j\) the two phase variants \(\zeta\ne i/j\) give two pair ties.
With \(p=\bar i a\) and \(q=\bar j b\) they imply
\[
    p=\bar q,\qquad
    \operatorname{Re}q\ge\sqrt3\,|\operatorname{Im}q|.       \tag{MP1}
\]
For the identity, the two equalities are
\(\operatorname{Re}[(1-\bar \xi)(p+\xi q)]=0\) for
\(\xi=\omega,\omega^2\). Their sum and difference set
\(\operatorname{Re}(p-q)=0\) and
\(\operatorname{Im}(p+q)=0\). Then \(p+\omega q\) and
\(p+\omega^2q\) point along the two relevant pair bisectors,
with respective signed sizes \(2\operatorname{Re}
(e^{i\pi/3}q)\) and \(2\operatorname{Re}(e^{-i\pi/3}q)\).
For the corresponding two labels to tie as winners, both signs
must be nonnegative. This proves the wedge restriction. When
\(q\ne0\), the merged phase has a strict label-\(i\) winner at
the seam, since \(p+q=2\operatorname{Re}q>0\).

Independently conjugate the all-equal labels by
\(u_0\mapsto i^2\bar u_0\), fixing the local label \(i\).
This gives another balanced maximizer by character
orthogonality. Denote its price by \(B^{(i)}\). Its analog
of (MP1) on the same seam reads
\[
      i^2\overline{T_ru_0}-B^{(i)}=ij\bar b
                                    =T_ru_0-B .
\]
In particular
\[
 T_ru_0-i^2\overline{T_ru_0}=B-B^{(i)}                        \tag{MP2}
\]
on every seam of all-equal label \(i\), independent of
its cyclic-side label \(j\). Consequently
\(\operatorname{Im}(\bar i a)\) is constant on all these
seams, and \(\operatorname{Im}(\bar j b)\) is its opposite.
At a seam closure point where \(b=0\), (MP1) gives \(a=0\),
so \(B^{(i)}=i^2\bar B\). The seam values of both normalized
fields are then real for every seam of all-equal label \(i\).

Away from a common zero of \(a,b\), the two labels of a
seam are locally fixed. Their arguments in (MP1) select
unique labels since the three angular cones about the roots
have half-angle \(\pi/6\). There can be no neighboring
pure/pure or all-equal/all-equal interface by their zero
conditions. Both kinds of phase are therefore separated
locally by one regular analytic curve. To see the last
claim, at least one of the two nonmerged phase variants has
a pair tie strictly above its third score by (MP1).
Its binary gradient is nonzero by (G20), and the implicit
function theorem gives the curve. A different topology of
the seam can occur only at a common zero.
[Binary gradient and genuine triple regularity](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

The merged assignment has an isotropic centroid matrix on
the centered label plane. Indeed only the positive rotation
character contributes in Hermite degree one, so its complex
first Hermite projection is \(c(x_1+i x_2)\). The full cell
moment rank theorem forces \(c\ne0\), and changing the
physical frame makes \(c\) positive real. The complex
degree-two projection has only the invariant radial term and
the positive character term \((x_1-i x_2)^2\).
Consequently the aligned Hermite head through degree two
has at most five real coordinates. The full moment-rank
theorem also excludes assignments made entirely of
all-equal orbits.

## MP2. A rotation-invariant seam is impossible

Suppose a connected regular real-analytic curve \(\Gamma\)
is invariant under \(R\) and contains a nonempty open
arc with all-equal label \(i\) on one side and cyclic
label \(j\) on the other. The sides of this arc are meant
locally, with constant original labels in the respective
open sides. Such a curve cannot occur at a maximizer.

The equation \(a=ij\bar b\) on that arc extends along
\(\Gamma\) by the identity theorem for real-analytic
functions on a connected curve. Since \(a(Rx)=a(x)\),
\(b(Rx)=\omega b(x)\), and \(R\Gamma=\Gamma\), the same
identity at \(Rx\) gives \(a=ij\bar\omega\,\bar b\) on
\(\Gamma\). Hence \(a=b=0\) on \(\Gamma\).

In the phase \(\zeta=i/j\), label \(i\) wins on both sides
and all adjusted scores tie on the arc. Therefore every
pair gap between \(i\) and a different label has zero
gradient there. The gap is analytic, is nonnegative on a
whole neighborhood of each arc point, and vanishes at that
point. The two gap gradients together give
\(D(a+\zeta b)=0\) on the arc. Extend this analytic gradient
identity along \(\Gamma\), and differentiate the rotation
identities at \(x\) and \(Rx\). This gives both
\(Da+\zeta Db=0\) and \(Da+\zeta\omega Db=0\) along the
curve. Consequently \(Da=Db=0\) there. Either of the
other two phases has an ordinary binary interface on the
given arc, contradicting (G20).

The same conclusion holds for a connected \(R\)-invariant
type boundary whenever each point has a positive-angle open
cone of each adjacent type locally. This includes a positive
bounded Lipschitz radial graph separating the two orbit types.
Indeed at any such point no phase variant can have a
noncollinear triple by (OE3), since that would make the
orbit type locally constant. Thus each of the three phase
variants has at most two tangent rays by (G20). In their
overlay the allowed tuples are the three constant tuples
and the three positive cyclic tuples. Each tuple change
costs at least two coordinate jumps. A same-type change
costs three. Both types appear on positive-width open
angular intervals by the cone assumption, and the number
of type changes is even. The total coordinate jump budget
is at most six. There are exactly two type changes and
no same-type change. At least one coordinate changes at
both rays, so the two rays are antipodal by its binary
tangent pattern.

Let the two tangent tuples have all-equal label \(i\)
and cyclic label \(j\). The phase \(\zeta=i/j\) is
tangentially constant in every generic direction. It has
only that one strict winner in a small ordinary
neighborhood: if two or more strict winners accumulated,
(G20) would produce at least two positive angular winner
sectors, including for a collinear genuine triple. It
follows that on the two types in that neighborhood the
original labels are fixed as \(i,j\). Either nonmerged
phase has a binary jump separating the types and has
nonzero pair gradient by (G20). Its analytic zero set is
therefore the type boundary locally. This yields a
connected regular analytic boundary, excluded by the
previous argument.

It follows that any maximizer with no two-equal orbits
and radial all-equal orbit support is a centered simplex,
for every \(0<r<1\). If the two orbit types both occur,
the finite local analytic stratification of the three
rotated winner assignments gives a circular seam of
positive radius with a clean arc of the above form.
Indeed each of the finitely many analytic pair gaps of the
three rotated assignments restricts to a nonzero analytic
function on a generic radial line. The first nonzero homogeneous
Taylor term at the origin rules out an identically zero
restriction except in finitely many directions. On each
compact interval of positive radii the generic line has only
finitely many gap zeros. Choose a line where Fubini also
identifies the orbit type with its radial profile almost
everywhere. If both types have positive measure, the profile
has a jump between two open annular collars.

To obtain a clean arc on the boundary circle, use local
analytic radius-angle coordinates. For each pair gap the
first non-identically-zero radial Taylor coefficient at that
radius is analytic in the angle and nonzero away from a
finite set of angles. A gap nonzero at the boundary uses its
zeroth coefficient. If all coefficients vanished identically,
the gap would vanish on an open annulus and hence everywhere.
Choose an angle away from the finite exceptional sets for
all pairs and all three variants. Each pair gap then has a
constant strict sign on each local side of the circle. The
winner tuples are constant there, giving the required arc.

If only the all-equal type occurs, all cell centroids
vanish by rotation invariance, contradicting full moment
rank. If only all-distinct orbits occur, all circular
widths are \(1/3\), including before the merging step.
The strict circular balance comparison (G7) forces the
original partition to be the centered simplex. Thus no
size restriction on the all-equal component is needed in
this radial class.
[Strict equal-circle comparison](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#circular-balance-and-compatibility-of-first-angular-moments)

The merged partition also has a type-homogeneous
neighborhood of the origin. Otherwise a clean type seam
accumulates there, by the finite local analytic
stratification of the phase winners. Equivariance gives
\(b(0)=0\), hence \(a(0)=0\) by (MP1). Invariance gives
\(Da(0)=0\); the real linear map \(Db(0)\) commutes
with \(R\), so it is zero or invertible. If it is zero,
all phase pair gradients vanish at a limit of actual
binary jump arcs, contradicting (G20). If it is invertible,
\(a=O(|x|^2)\) and \(|b|\) is bounded below by a positive
multiple of \(|x|\) near the origin. For all-equal
label \(i\) to win every variant, each comparison with a
different label \(k\) requires
\[
  \operatorname{Re}((\bar i-\bar k)a)
       \ge\max_{\zeta^3=1}
                \bigl(-\operatorname{Re}((\bar i-\bar k)\zeta b)\bigr)
       \ge|\bar i-\bar k|\,|b|/2 .
\]
This is impossible for a sufficiently small nonzero \(x\).
Thus the two types cannot both accumulate at the origin.

An all-equal core has one constant label. If \(Db(0)\)
is invertible, its zeros are locally isolated at the
origin, whereas any all-equal/all-equal jump requires
\(b=0\) along the arc. If \(Db(0)=0\), every adjusted
score gradient is zero at the origin and (G20) likewise
forbids an accumulating jump. A cyclic core has a genuine
centered triple since rotation cycles its labels, and its
score derivative \(Db(0)\) must be nonzero by
(G20). Its opening angles are \(120^\circ\).

A related local continuation forbids the following
one-sided cusp. Its upper and lower open exterior regions
have two different all-equal labels \(i,k\).
The thin cusp on one side of the vertex has one cyclic
label \(j\), and the other side of the vertex has a direct
interface between the two all-equal regions. On the direct
interface \(b=0\) and the \(i,k\) gap of \(a\) vanishes.
The binary gradient in any phase variant is nonzero at the
vertex by (G20), and the analytic binary curve of the
phase \(\zeta=i/j\) is its unique local continuation.
On the cusp boundary adjacent to \(k\), this same phase has
an actual \(i,k\) interface, which must be on that continuation.
The phase \(\zeta'=k/j\) yields the corresponding assertion
for the cusp boundary adjacent to \(i\). Both phase gaps
vanish along the continued direct interface by analytically
extending the separate \(a\) and \(b\) identities. Thus the
two cusp boundaries coincide, a contradiction. Swapping the
roles of the all-equal and cyclic phases gives the dual
restriction. Choose the two independent relabelings of the
all-equal term aligning its cusp label with the two exterior
cyclic labels. For each relabeling the direct cyclic/cyclic
arc has its adjusted invariant field zero and the relevant
pair gap of \(b\) zero. The same continuation argument applies.

## MP3. A local analytic obstruction to using only the gluing conditions

The coexistence in (MP1) is compatible with a genuine
rank-one junction for an entire set of phase variants.
In tangent and normal coordinates \(s,t\), set \(L=s^2\) and
\[
  a_*(s,t)=\tfrac12(1+\omega)L+(\omega-1)t,\qquad
  b_*(s,t)=L .
\]
The three score fields \(a_*+\omega^j b_*\), \(j=0,1,2\),
have the following ordered winner tuples off the two seams:
\[
 \begin{array}{c|c}
 t<-L/2 &(1,1,1)\\
 -L/2<t<L/2 &(1,\omega,\omega^2)\\
 t>L/2&(\omega,\omega,\omega).
 \end{array}
\]
For \(L>0\), at the left endpoint \(a_*=b_*=L\),
the variants \(j=1,2\) tie their cyclic label with \(1\), and
variant 0 has a strict label-1 winner. At the right endpoint
\(a_*=\omega L,\ b_*=L\) the variants \(j=0,2\) tie
their cyclic label with \(\omega\), and variant 1 has a
strict label-\(\omega\) winner. No one margin of the cyclic
winner is zero at both endpoints. Interpolating linearly in
\(t\) proves the middle interval. The direction
\(\omega-1\) is strictly in label \(\omega\)'s winning
sector; its negative is strictly in label 1's winning
sector. This proves the two exterior intervals, including
\(s=0,\ t\ne0\). More quantitatively, every active margin
in the three open regions is bounded below by
\[
    c_* \min\{|t-L/2|,|t+L/2|\}
\]
for a fixed \(c_*>0\), by the same endpoint interpolation and
the two exterior slopes. The bound also holds when one
independently permutes the all-equal roots and the cyclic
roots by rotation or conjugation. In fact for the real-valued
\(b_*\) these operations reduce to phase shifts of \(b_*\)
and simultaneous complex conjugation and rotation of the
score plane. Their tuples change according to the requested
root permutations.

For \(j=2\), the point \(s=t=0\) is a genuine two-sided cusp.
The third winner region has width \(s^2\) and the three
normal score slopes are \(-3/2,3/2,0\), all distinct.
Each of the other variants has a regular binary interface
through the point. In a sufficiently small neighborhood all
active pair gradients along the binary arcs are bounded
away from zero. Thus both the first-order gradient
nondegeneracy and the local finiteness of reciprocal-gradient
integrals hold.

The local construction can be realized by globally analytic
fields with the exact rotation characters. Let \(x_*=(1,0)\),
and set
\[
 s_j(x)=(R^{-j}x)_2,\quad t_j(x)=(R^{-j}x)_1-1,\quad
 P_j(x)=t_j(x)^2-\tfrac14s_j(x)^4,\quad
 M_j(x)=\prod_{k\ne j}P_k(x).
\]
Put
\[
 A(x)=\sum_{j=0}^2 M_j(x)a_*(s_j(x),t_j(x)),\qquad
 C(x)=\sum_{j=0}^2 \omega^j M_j(x)b_*(s_j(x),t_j(x)).
\]
Then \(A(Rx)=A(x)\) and \(C(Rx)=\omega C(x)\). Near
\(x_*\), \(M_0>0\) since \(P_1(x_*)=P_2(x_*)=135/64\).
The \(j=0\) terms give the local example multiplied by
\(M_0\); the other terms are bounded in modulus by a constant
times \(|P_0|\). Every score margin perturbation, for any of
the finitely many variants, is therefore bounded by
\[
   C_* \min\{|t_0-s_0^2/2|,|t_0+s_0^2/2|\}
        \max\{|t_0-s_0^2/2|,|t_0+s_0^2/2|\}.
\]
Shrink the neighborhood so that the last factor times
\(C_*\) is less than \(c_*M_0\). All the strict winners and
the seam ties remain the same for every variant. The
rotation identities give the claimed orbit tuple patterns
also near both other copies of \(x_*\). Multiplying both
fields by a common positive radial Gaussian taper preserves
all these assertions and produces bounded globally analytic
fields.

For any prescribed \(r>0\), a sufficiently slow taper also
makes these fields, up to their constant prices and a
positive common scale, Gaussian score fields of some
balanced fractional assignments. Indeed, for
\(c\in(0,r^2/(2(1-r^2)))\), choose
\[
        h={c\over r^2-2c(1-r^2)}>0 .
\]
Applying \(T_r\) to \(e^{-h|x|^2}\) times a polynomial of
degree at most \(k\) gives \(e^{-c|x|^2}\) times a
polynomial of degree at most \(k\). The map on the
polynomials is triangular by degree with nonzero leading
factor in each degree. This follows by completing the
Gaussian square: the tilted conditional Gaussian has
mean \(rx/(1+2h(1-r^2))\) and constant positive covariance.
It follows that the tapered fields have bounded complex
preimages. Subtract the Gaussian mean of each preimage and
multiply by a sufficiently small common constant so every
encoded preimage \(v\) has \(\|v\|_\infty\le1/2\).
The probabilities \((1+2\operatorname{Re}(\bar i v))/3\)
then have sum one, are nonnegative, and each has mean
\(1/3\). A constant price restores the subtracted mean in
the adjusted scores.

The construction permits the simultaneous analytic gluing
constraints, rotation covariance, balanced fractional score
realizability, and a type seam with a degenerate junction.
It does not identify the preimages with their own ordinary
winner indicators or satisfy the actual second-variation
inequality globally. Excluding coexistence requires this
global feedback or a further consequence of true maximality.
The unconditional correlation intervals are unchanged.
