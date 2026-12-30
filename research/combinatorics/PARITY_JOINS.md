# The cost of forcing a join into a dual perfect matching

Let \(G\) be a simple sphere triangulation, \(T\) its odd-degree vertices,
and \(H\) its cubic dual. A \(T\)-join \(J\) is a set of edges with odd
degree precisely at \(T\). Call it extendible when its dual edges \(J^*\)
lie in a perfect matching of \(H\).

**Theorem (Linear gap for extendible joins).**
For every even \(k\ge6\) there is a simple sphere triangulation
of minimum degree five with no separating triangle or quadrilateral
and no five-cycle having at least two vertices on each open side.
Its minimum \(T\)-join has size \(3k\) and its
minimum extendible \(T\)-join has size \(4k\).
The optimum with separate fractional join and matching marginals
is \(7k/2\). The order is \(O(k)\). Some minimum joins give
external bisections on the dual. For every such minimum join at least
\(k/2\) vertices on each side remain unmatched in any attempt to extend
\(J^*\). These examples are four-colourable by construction.

## Why this extension matters

A join gives a signing of the dual vertices, unique up to a global reversal,
whose same-sign edges are precisely \(J^*\). Indeed \(E(G)-J\) has all
degrees even, so its dual is a cut. This also follows by integrating around
the faces of the dual. The converse is immediate. Thus shortest joins
correspond to maximum cuts, which in a cubic graph have at most one
same-sign edge at each vertex by flipping any violating vertex.

As shown by [the two binary codes](KEMPE_PARITY.md#the-binary-codes-on-the-two-sides),
extendibility is the extra condition that supplies a successful
first bit for the four-colouring. The distinction between an external
bisection and the necessary cut inequalities is also explained there.

**Proof.**

## A disk on a hexagon

Use indices modulo three. Start with a triangle on \(a_0,a_1,a_2\).
Outside each side \(a_i a_{i+1}\) add the triangle with apex \(b_i\).
Place \(c_i\) outside the arc \(b_{i-1},a_i,b_i\), joining it to all
three vertices of that arc. Then place \(X_i\) outside
\(c_i,b_i,c_{i+1}\) and finally \(C_i\) outside
\(X_{i-1},c_i,X_i\), each joined to its three indicated neighbours.
These operations add triangles along boundary arcs, giving a disk of
22 triangles with boundary
\[
                 X_0,C_1,X_1,C_2,X_2,C_0 .
\]
The degrees of \(a_i,b_i,c_i,X_i,C_i\) in the disk are \(5,5,6,5,3\),
respectively.

Replace \(k\) vertex-disjoint closed stars of degree-six vertices in an
even triangulation by these disks, identifying the old link and the new
boundary cyclically. Exterior degrees go up by two at \(X_i\) and stay
fixed at \(C_i\). Thus each disk contributes just six odd vertices,
the \(a_i,b_i\). No edge joins odd vertices in different disks.

A join uses at least three edges incident to the odd vertices of each
disk. If exactly three, they pair those six vertices. Each \(b_i\)
must use either \(a_i\) or \(a_{i+1}\), giving precisely two possibilities
\[
   J_0=\{a_i b_i:0\le i<3\},\qquad
   J_1=\{a_{i+1} b_i:0\le i<3\}.
\]
Thus \(3k\) is attained. But in either case the three triangles next
to the central face are already matched by the dual of the join. This
strands the central face, which has no available partner. Hence an
extendible join needs at least four edges incident to the six odd
vertices of each disk, giving the lower bound \(4k\).

For equality take a proper three-colouring of the host in which the
removed centres have colour 2. Such a host is given below. On each
boundary 0 and 1 alternate. If \(X_i\) has colour 0, assign the interior
colours in index order as follows.
\[
      a=(3,0,2),\qquad b=(1,1,1),\qquad c=(2,2,3).
\]
Otherwise interchange 0 and 1 and also 2 and 3. The indicated neighbours
show this is a proper four-colouring. Under the first bit given by
colour parity the four edges
\[
               a_0 b_0,\ a_1 a_2,\ b_1 c_2,\ b_2 c_2
\]
all have equal endpoint bits. Their union over the disks is a \(T\)-join.
The dual of all equal-bit edges is a perfect matching containing its dual.

## The obstruction survives a balance constraint

Signs on the old host triangles alternate across every edge, for example
by the cyclic order of the three colours relative to a fixed orientation.
Their sum is zero, by counting adjacencies, and each deleted star loses
three of each sign. At a replacement disk use the following signs up
to a common reversal. Give the central face sign \(s\) and all three
\(a_i a_{i+1} b_i\) sign \(-s\). Use
\[
\begin{array}{c|cc}
 & -1 & +1\\ \hline
 &a_i b_i c_i & a_{i+1} b_i c_{i+1}\\
 &X_i b_i c_{i+1} &X_i b_i c_i\\
 &C_i X_i c_i & C_i X_{i-1} c_i
\end{array}
\]
on the other faces. At the outer boundary the signs alternate
independently of \(s\), so one common reversal if needed agrees with
the old star on boundary edges. For \(s=+1\) only the duals of \(J_0\)
join like signs, and for \(s=-1\) only those of \(J_1\) do.
The sum of the signs in the disk is minus twice its central sign.
Choosing half the central signs each way gives an external bisection,
and for any balanced minimum join there must be equally many centres
of each sign. Every centre is isolated after removing the matched
endpoints, proving the claimed lower bound on unmatched vertices.

## Hosts of minimum degree five after replacement

Subdivide every face of the octahedron into the regular triangular mesh
of side \(L\), a sufficiently large multiple of three. Each original
corner has degree four and all other vertices have degree six. Orient
the original faces alternately relative to the sphere orientation
(their dual is the cube), so the two directions along a shared side
agree. On each face use barycentric integer coordinates \(i,j,h\)
in the chosen cyclic order with sum \(L\), colouring by \(j-h\)
modulo three. A cyclic change does not change this residue because the
sum of the coordinates is divisible by three. Along a
directed side the colour increases by one, so adjacent faces agree.
Every mesh edge changes the residue and all six old corners have
colour zero.

For each old corner choose a neighbouring vertex of colour 2, using
the six as centres. For large \(L\) their closed stars are disjoint.
Place the corresponding disks with the old corner at an \(X\) position,
raising its degree to six. Choose the other \(k-6\) centres of colour 2
well inside the original faces, mutually at distance at least three and
away from the old corners. This is possible for fixed \(k\) as \(L\)
increases since there are unboundedly many such interior vertices, and
each choice excludes a bounded number of others. No old vertex remains
of degree below six, and the interiors of the new disks have degrees
five and six. This completes the construction of the host.

## The optimum for separate convex hulls

Identify primal and dual edge indices. Let \(x\) be a convex combination
of incidence vectors of \(T\)-joins and \(y\) a convex combination of
incidence vectors of dual perfect matchings. Minimise \(\sum_e x_e\)
subject to \(x\le y\). For the family above the answer is \(7k/2\),
so the integral optimum is \(8/7\) times the fractional one.

In each disk the three ear faces \(a_i a_{i+1}b_i\) have total
\(y\)-mass three, counting face incidences. The central triangle already
uses mass one. Hence total \(x\)-mass on the six edges from the \(a\)'s
to the \(b\)'s is at most two. The three \(b_i\) have total \(x\)-degree
at least three, so at least one unit of mass joins them to even vertices.
Total \(x\)-degree at the six odd vertices is at least six. Therefore the
mass incident to these six vertices, counting each edge only once, is
at least \((6+1)/2\). These edge sets are disjoint between disks.

For equality, in each disk take half the uniform average over rotations
and reflections of \(J_0\), and half the corresponding average for the
four-edge join displayed above. These permutations only act within one
disk, and every resulting set has the required six odd vertices. Choosing
independently in each disk gives a convex combination of joins on the
sphere. The mass on each \(a_i b_j\) edge is
\((3/6 + 1/6)/2=1/3\), on each \(a_i a_{i+1}\) and \(b_i c_j\) edge
it is \(1/6\), and elsewhere zero. Use the exhibited proper four-colouring
to mark each edge by the nonzero binary difference of endpoint colours.
The three labels occur once each on every triangle, giving three dual
perfect matchings. Their uniform average is \(y_e=1/3\) everywhere.
This proves the assertion without invoking the Four Colour Theorem or
a description of either convex hull by inequalities.

## Why short separating cycles are absent

Choose the centres pairwise at coordinate distance at least 20 in the
maximum norm, with the additional centres also at least 20 from the
old octahedron corners. Use the integral octahedron
\[
                        |x|+|y|+|z|=L
\]
for the mesh. This spacing still allows \(L=O(\sqrt{k})\) by choosing
a sufficiently large constant, since one face has order \(L^2\)
interior vertices of colour 2 and one choice excludes only a bounded
number of others. Take \(L\ge 90\).

Give the new interior vertices the coordinates of the removed centre.
Every edge changes each coordinate by at most one. On a cycle of
length at most five each coordinate therefore ranges over an interval
of length at most two. After permuting and reflecting coordinates,
the entire cycle lies well inside \(x>0\), since one of its vertices
has a coordinate of absolute value at least \(L/3\). Project to the
\((y,z)\)-plane. This chart is the diamond \(|y|+|z|<L\) made of
four triangular lattice sectors meeting at the old corner. In each
quadrant the axes of the grid are horizontal and vertical, and
diagonals join consecutive points on the same level of \(|y|+|z|\).

Draw each disk inside its old hexagonal star. The bounded side of the
cycle lies in the coordinate rectangle just found enlarged by one
on each side, since each replaced star stays within one of its centre.
This rectangle of side lengths at most four is inside the chart.
It meets at most one replacement, since in this chart differences in
\(x\) are bounded by the sum of absolute differences in \(y,z\).

To work with only one replacement, consider two cases. If the rectangle
meets no replacement other than possibly the one next to the origin,
use the infinite four-sector plane with that replacement. If it meets a
different replacement, it misses the origin and its star. The rectangle
is then entirely in one of the half-planes \(y>0,y<0,z>0,z<0\).
The two quadrants in that half-plane embed together into the ordinary
triangular lattice. For instance for \(y>0\) use \((y,z)\) for
\(z\ge0\) and \((y-z,z)\) for \(z<0\). Both halves now use the
same diagonal direction. Use the infinite lattice with just this
replacement. The short cycle and its bounded disk are unchanged
in the chosen plane.

In either plane all degrees are at least six except the six degree-five
vertices \(a_i,b_i\). A cycle enclosing all six has length at least six.
Indeed they have six disjoint paths to infinity, starting with
\(a_i,c_i,C_i\) and \(b_i,X_i\). In the ordinary lattice extend them
radially from the six rim positions. In the four-sector plane take
the removed centre at \((1,0)\) by symmetry. Its neighbours are
\[
           (0,0),\quad (0,\pm1),\quad (1,\pm1),\quad (2,0).
\]
From the origin go along the negative horizontal axis, from
\((0,\pm1)\) go vertically away from the origin, and from the last
three positions go horizontally to the right.

Suppose a cycle of length at most five encloses at least two vertices.
Choose such a disk with the fewest faces. A chord would split it into
disks of perimeter at most four, one enclosing at least two vertices,
since one interior vertex alone would have degree at most four.
Exactly two interior vertices are also impossible. A triangulated disk
of perimeter \(p\) with two interior vertices has \(p+3\) nonboundary
edges, giving at most \(p+4\le9\) interior incidences. At least ten
are required. Every boundary vertex thus has disk degree at least
four. Degree two would give an ear or an empty triangle, and at
degree three replacing the vertex by its only interior neighbour
gives a smaller disk still enclosing at least two vertices.

Now the disk identity
\[
  \sum_{\mathrm{interior}}(6-d)+\sum_{\mathrm{boundary}}(4-d)=6
\]
with degrees taken in the disk forces all six degree-five vertices
inside. This contradicts the six paths. Hence one side of every
short cycle contains at most one vertex. For a triangle or quadrilateral
even one is impossible by minimum degree. This proves the claimed
internal six-connectivity. \(\square\)

## Small instance and replay

One can also glue two copies of the displayed disk directly along
the hexagon, matching \(X\) positions to \(C\) positions. The six
seam degrees are \(5+3-2=6\). The two colourings fit after exchanging
0 with 1 and 2 with 3 in one copy. The same join bounds and fractional
witnesses give costs 6, 7 and 8 on this 24-vertex sphere.

    python3 -B research/combinatorics/replay/check_kempe_parity.py

The internal CPython 3.12.3 controls check the disk signs, colour
assignment, fractional masses and the two-disk gluing, including its
induced cycles of lengths three to five. The proof for arbitrary
orders uses the construction above.
