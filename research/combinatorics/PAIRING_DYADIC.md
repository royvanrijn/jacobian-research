# Powers of two in the rank-four incidence test

Let \(G\) be a simple sphere triangulation with minimum degree five,
all triangles facial and no induced quadrilateral. This includes the
internally six-connected case. Put \(n=|V(G)|\),
\(t=\chi_G(4)/24\), with \(\chi\) the labelled chromatic count.
As in [the vertex incidence formula](PAIRING_PLANAR.md#vertex-cuts-in-the-row-space),
\(R_v\) counts rank-four star solutions whose row space contains
the vertex cut at \(v\), and \(R_{vw}\) requires both cuts.

There is a gap in the possible valuations. With \(v_2(0)=+\infty\),
put
\[
 k=\left\lceil\frac{n+18}{43}\right\rceil,\qquad
 h=\min\{n-7,\ \lceil n-3-k\log_2(4/3)\rceil\}.
\]
At **every** vertex of degree five or six we get
\[
 \begin{array}{ll}
 t>0 &\Longrightarrow\quad v_2(R_v)=v_2(t)<h,\\
 t=0 &\Longrightarrow\quad v_2(R_v)\ge n-5 .
 \end{array}                                                     \tag{1}
\]
The two implications use different arguments. The first is a packing
bound. The second uses switches across a boundary with one extra
vertex. It also forces even counts on many smaller planar graphs.

This leaves open the exclusion of the second case without using the
Four Colour Theorem. We give internally six-connected examples with
positive \(t\) and valuations growing at least as fast as \((n-2)/6\).
Thus bounding the valuation by an absolute constant cannot work.

## An exponential reduction in the number of colourings

[Seymour, Theorems 1.1 and 1.2](https://web.math.princeton.edu/~pds/papers/fourcolourings/paper.pdf)
gives the biwheel extremum for simple sphere triangulations on at
least five vertices and a constant factor improvement for
non-biwheels. We use the triangle ordering argument there. The
short-cycle assumptions permit a factor saving at linearly many
disjoint places.

**Theorem (Packing vertices and edges).**
With the above hypotheses,
\[
                 t\le 2^{n-3}(3/4)^k.                           \tag{2}
\]

**Proof.**
Use two kinds of disks. The first is the union of the faces at
a vertex of degree five. The second is the union of the faces at
the endpoints of an edge joining two degree-six vertices. The
vertices at which the faces are taken are the centres. Each disk
consists of the centres and their neighbours, with all noncentres
on its boundary. In fact the two links in the second case have
just the two common neighbours of the edge in common, by faciality.
The outside neighbour paths join at these neighbours to give a
simple octagon. Thus the two types have respectively 6 and 10
vertices, and 10 and 19 edges within the disks.

Starting with \(Z=\varnothing\), add any such disk whose centres
are outside \(Z\) and which meets \(Z\) in at most one vertex.
Adjoin all its vertices to \(Z\) and continue until impossible.
No new centre can see an earlier centre since all neighbours of
the earlier centre were marked. Write \(z=|Z|\), \(e_Z=|E(G[Z])|\)
at termination, and \(r\) for the number of disks.

Let \(X\) be the vertices outside \(Z\) with a neighbour in \(Z\).
Let \(f\) count degree-five vertices outside \(Z\), and let
\(b=\sum_{i\notin Z}\max(0,d_i-6)\), where \(d_i\) is the degree.
Every one of the \(f\) vertices has at least two neighbours in \(Z\).
Euler's degree sum gives
\[
 |X|+f\le |E(Z,V\setminus Z)|=6z-2e_Z-12+f-b .
\]
Among the vertices outside \(Z\cup X\), those of degree six form
an independent set \(I\) by termination. Each belongs to six faces
lying completely outside \(Z\), with no such face counted twice.
There are at most \(2(n-z)\) such faces by the planar edge bound
on the remaining vertices, counting at most two faces per edge.
Thus \(3|I|\le n-z\). All others outside \(Z\cup X\) are counted
at least once by \(b\). Consequently
\[
 n\le z+|X|+b+(n-z)/3,\qquad n+18\le10z-3e_Z\le43r .
\]
For the last inequality each new disk contributes at most 30 or
43 to \(10z-3e_Z\), since none of its edges were previously counted.

Delete the centres. The surviving faces are connected across
edges. Indeed the union of the chosen closed disks has connected
complement in the sphere. Each disk was attached at at most a
point, so each connected component of the union has arbitrarily
small closed disk neighbourhoods, obtained by thickening the point
joins in order. Disjoint such neighbourhoods avoiding any two
prescribed exterior points show the points can be joined in the
complement. A path between face interiors there can be taken to
avoid vertices and cross edges transversely. Every surviving vertex
is on a surviving face. At a shared boundary vertex the intervals
of the link occupied by the disks are proper and vertex-disjoint,
since even one shared link vertex would give a shared edge.
At least one link edge therefore remains.

If there are \(r_1\) single centres and \(r_2\) pairs, the exterior
has at most \(2^{n-r_1-2r_2-3}\) colourings modulo permutation.
Fix a triangle and traverse the surviving faces across edges.
Every new vertex has at most two choices. At a single centre an
odd rim leaves at most one choice. At a pair each centre has a list
of at most two colours since two adjacent neighbours are already
coloured. Both lists exclude a common neighbour's colour. If both
have size two they intersect, giving at most three assignments to
the edge. This proves
\[
 t\le 2^{n-3}(1/2)^{r_1}(3/4)^{r_2}
 \le 2^{n-3}(3/4)^k .\qquad\square
\]

## How many rows carry the same residue

Write \(C\) for the space of binary vertex potentials modulo
constants. At every triangle the star test on \(B\in\bigwedge^2 C\)
asks for value one on the wedge of two edge evaluations. A rank-two
solution corresponds to a four-colouring up to permutation.
For \(a\in C\setminus\{0\}\) let \(Z_a\) count rank-four star
solutions with \(a\) in the row space, so \(Z_{s_v}=R_v\).
Define \(L_a\) on all \(n\) vertices by retaining just the edge
between the equal bits at each nonconstant triangle. Ignore
repetitions and include isolated vertices. Let \(c_a\) be its
number of components.

**Proposition (A row residue).**
If some triangle is constant on \(a\), then
\[
                      Z_a+t\equiv0\pmod{2^{c_a-2}} .            \tag{3}
\]
If a triangle is constant and \(c_a\ge h+2\), the least nonnegative residue of
\(-Z_a\) modulo \(2^h\) equals \(t\). This always holds at degree
five or six. For large \(n\) it also holds simultaneously on all
nonzero rows in a subspace of dimension proportional to \(n\).

**Proof.**
Project the alternating tensors modulo \(a\). As in the
[proof for a vertex](PAIRING_PLANAR.md#vertex-cuts-in-the-row-space),
rank drops by two exactly for a row space containing \(a\).
A constant triangle prevents projection to zero. Thus precisely the
\(Z_a+t\) solutions project to rank two. The lifts of any one such
projection differ by \(a\wedge f\) with \(f\) a vertex function
modulo constants and \(a\). Homogeneity of this difference says
exactly that \(f\) is constant on the components of \(L_a\).
Both quotiented directions are independent and satisfy this
requirement. Every nonempty fibre therefore has size \(2^{c_a-2}\).

By (2) and the [two-wheel bound](PAIRING_PLANAR.md#recovering-the-colour-count-from-one-vertex)
we have \(t<2^h\). The exponent in (2) is nonintegral since no
positive power of \(4/3\) is a power of two. For a vertex cut,
\(L_a\) consists of the rim and isolated vertices, giving
\(c_a-2=n-1-\deg v\). More generally choose
\(\lfloor(n-h-2)/6\rfloor\) vertices of degree at most six.
There are enough since Euler gives at least \((n+12)/2\) such
vertices using minimum degree five. Their cuts are independent.
At most \(n-h-2\) triangles meet the chosen set, so every row
in its span misses a triangle and \(L_a\) has at most \(n-h-2\)
edges. The dimension grows linearly by the definition of \(h\).
This also proves the first implication of (1).
\(\square\)

The complete fibres in (3) explain a difficulty with the valuation
approach. If \(t=0\) the projection has no rank-two lifts to remove.
The entire rank-four count then splits into full fibres, even if
the projected equations have many solutions.

## Parity within a trapped class

A Kempe change interchanges two colours on a component induced by
those colours. Fix \(v\) of degree \(d\), and a class \(K\) of
proper four-colourings of the triangulated disk \(G-v\) under these
changes. It is **trapped** if every colouring in it uses all four
colours on the rim. Whole-palette permutations preserve \(K\).
Let \(F_K(w)\) count its extensions of one fixed named proper rim
word \(w\). For a four-colour word this is the number of unlabelled
class members of that pattern.

**Theorem (Parity after exposing one triangle).**
For a trapped class with \(5\le d\le 10\), the class size modulo
permutation is even. For each rim position the number of those
members with a singleton colour at that position is also even.
For \(d=5,6,7\) every \(F_K(w)\) is even.

At degree five fix any rim edge and the third vertex of its incident
disk triangle. For each four-colour rim word, the two choices at
the third vertex give **equal numbers** of extensions in \(K\).
The counts are the same across all five patterns up to renaming.
In particular the unlabelled class size is a multiple of ten.

**Proof.**
Our switching argument uses the noncrossing pairings from
[Dvořák and Lidický, Observation 4 and Theorem 5](https://arxiv.org/pdf/1907.04066#page=4).
We need the constraint on a single class after deleting and
restoring an edge, so we verify it here.

Delete one rim edge \(r_{d-1}r_0\) to expose the third vertex
\(z\) on the disk side. It is off the old rim since that rim is
induced by faciality of triangles in \(G\). The new rim is
\((z,r_0,\ldots,r_{d-1})\). Call a proper new word legal when
\(r_{d-1}\) and \(r_0\) have different colours, and dead when
it is legal and uses fewer than four colours on the old rim.
Only legal words count. Record one coordinate for each legal
word up to renaming, with value the count for a fixed naming
in the original class. Dead coordinates are zero.

View a colour as two bits. Fix the high bits on the new rim.
In the remaining triangulated disk draw the dual of the edges
changing high bit. This gives circles and paths pairing the
boundary transitions without crossings. A cut at position \(i\)
is just before that position. For a pair of cuts \(i<j\), flip
the low bit on one side of the path, choosing the side whose rim
positions form \([i,j)\). Each flip keeps the high bits, and
any combination preserves properness on the remaining disk.
Include the global interchanges within each high-bit palette.

Crucially, whenever the resulting word is legal, this combined
change is also a sequence of Kempe changes on the **original**
disk. The low-bit flip indicator is constant on every component
of a fixed high bit. If the restored edge has equal high bits,
legality at both ends of the operation forces the indicator
to agree across this edge as well. If the high bits differ, it
does not join two components of a single palette. We can therefore
switch the indicated whole components in the original disk.
This argument does not require each intermediate interval flip
to restore the edge.

For fixed high bits and pairing, the counts in any orbit of these
flips are equal on its legal words. Indeed the change is invertible
and preserves the high-bit graph and its paths. An orbit meeting
a dead word has all legal counts zero. Among words with fixed high
bits, two namings of the same pattern differ only by permutations
within the palettes. Thus on passing to patterns use one entry per
pattern, without an orbit-size weight.

It follows that for each high-bit word the restricted count vector
is a sum of the surviving orbit indicators with integer
multiplicities. At degree five join two live coordinates whenever
they have the same membership in every surviving orbit for a
common high-bit word. The ten live coordinates are connected by
these equalities. This proves the integral assertion.

For the other conclusions take the span of the indicators over
\(\mathbb F_2\) for each high-bit word and impose all these
restrictions on the legal coordinates. Sum over the exposed
letter to return to the original four-colour patterns. There
are exactly two named choices for the exposed letter and the
old four colours have trivial stabilizer. Intersect the resulting
spaces over all rotations and reversals of the rim, since we
may expose any edge in either direction.

Here is the finite elimination in
[the checker](replay/check_pairing_dyadic.py), function **check_rim**.
The columns give the numbers of legal and dead patterns, the rank
of the imposed equations including dead coordinates, the number
of old four-colour patterns, and the dimensions after summing and
then intersecting.

| \(d\) | Legal | Dead | Rank | Old | Summed | Intersected |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 20 | 10 | 19 | 5 | 0 | 0 |
| 6 | 61 | 21 | 55 | 20 | 2 | 0 |
| 7 | 182 | 42 | 157 | 70 | 10 | 0 |
| 8 | 547 | 85 | 458 | 231 | 41 | 6 |
| 9 | 1640 | 170 | 1350 | 735 | 134 | 48 |
| 10 | 4921 | 341 | 4025 | 2290 | 412 | 242 |

To replay the elimination, fix the first high bit to zero by
renaming. Skip the constant high-bit word since it has no live
coordinate. Choose a low bit at the start of each run and alternate
within it. Recursively pair the first transition to each possible
partner with evenly many intervening transitions. For each pairing
generate the interval orbit by adjoining its translate at every
pair. Discard illegal coordinates and then any orbit meeting a dead
coordinate. Row reduction and back substitution give the equations
orthogonal to the remaining indicators. The same operations project
the solution space and intersect its dihedral images. In every
row of the table the all-ones vector and each singleton indicator
on the old patterns reduce to zero against the final equations.
Thus their sums vanish modulo two even when the final space is
nonzero. The computation checks only boundary words and pairings.
\(\square\)

## Consequences of simultaneous vanishing

**Corollary (Even counts on smaller graphs).**
Suppose all homogeneous-plane incidences \(z_D\) vanish.
Write \(N_v=\chi_{G-v}(4)/24\) and \(S_{vw}=\chi_{G/vw}(4)/24\)
on edges. Then
\[
 10\mid N_v\quad(5\le\deg v\le10),\qquad
 20\mid N_v\quad(\deg v=6),\qquad
 6\mid R_{vw}=S_{vw}\quad(\min(\deg v,\deg w)\le10).
\]
At degree five or six \(2^{n-5}\mid R_v\).

If in addition all smaller simple planar graphs are four-colourable,
then \(N_v\ge40\) at degree six and \(S_{vw}\ge12\) on every edge
incident with such a vertex. Thus \(N_w\ge20\) at a degree-five
neighbour of a degree-six vertex.

**Proof.**
By the [plane criterion](PAIRING_PLANAR.md#vertex-cuts-in-the-row-space),
\(t=0\). Every deletion class is trapped. A singleton at \(w\)
on the rim of \(G-v\) counts exactly the colourings of the
contraction of \(vw\), by giving \(v\) that colour and identifying
the endpoints. Thus both normalized counts are even by the
preceding theorem. Combine this with the [deletion and contraction
congruences](PAIRING_PLANAR.md#congruences-without-a-degree-bound)
modulo five and three respectively. Every edge has a face
missing its endpoints here. Indeed the rim of a vertex of degree
\(d\) has at least \(d\) distinct outside neighbours, one across
each rim edge, since nonconsecutive contacts would give an induced
quadrilateral. So \(2d+1\le n\).

At degree six use the [reconstruction table](PAIRING_PLANAR.md#the-equality-case).
In its notation \(N_v=10(a+b)\), and \(a,b,x_j,y_j\) are
now all even. This gives the extra factor two. The vertex identity
\(R_v+t=2^{n-1-d}N_v\) proves the second implication in (1).

Under the smaller-graph hypothesis, identify positions \(0,2,4\)
of the six-rim in the empty face of the deletion. The rim has no
chords, so this gives a smaller planar graph without loops after
suppressing parallel edges. A colouring pulls back and must use
all four rim colours, forcing pattern 010203. Thus \(a>0\).
Rotating gives \(b>0\). Identifying \(1=5\) and \(2=4\) by two
noncrossing joins similarly forces pattern 012321, giving
\(x_0>0\), and rotating gives \(x_1,x_2>0\). These five positive
entries are at least two. The table gives \(S_{vw}\) as three
times \(x_j+a\) or \(x_j+b\), hence at least twelve. At degree
five the five patterns have equal count \(A\), so \(S_{wv}=3A\)
and \(N_w=5A\). This gives the last bound.
\(\square\)

For example, the locally consistent constant 21 in the earlier
linear equations is excluded. The constant 42 still passes the
displayed divisibilities and lower bounds. Take \(A=14\) at
degree five and \(a=b=6,\ y_j=4,\ x_j=8\) at degree six. This
is a check of the numerical restrictions alone.
The [interior component count](PAIRING_SWITCHES.md#effect-on-rank-four-incidences)
strengthens the degree-five divisibility to \(12\mid S_{vw}\),
ruling out 42 as well. It also raises the bound in the second
line of (1) to \(n-4\) at degree five.

## A linear obstruction on hexagonal tubes

**Theorem (Valuation on a cylinder).**
For the [capped hexagonal tubes](PAIRING_PLANAR.md#short-cycles-and-gluing)
\(S^j\) with \(j\ge5\), all vertices have degree five or six and
\(n=6j+8\). The spheres are internally six-connected. At every
vertex,
\[
 v_2(R_v)=v_2(t)=j+1+v_2(u_j)
                =\frac{n-2}{6}+v_2(u_j)
\]
for the positive integers \(u_j\) specified below. For every
\(l\ge0\), the equality \(v_2(u_j)=l\) holds on exactly two
residue classes of \(j\) modulo \(2^{l+2}\).

**Proof.**
The short-cycle verification and explicit colouring are given
in the linked construction. There are \(j+1\) hexagons and two
poles. Use its [five coordinates](PAIRING_PLANAR.md#transfer-on-fixed-words)
for extension counts of named words. In those coordinates the
initial column, transfer and final row for the normalized count
are respectively
\[
 b=(2,1,0,0,1)^{\mathsf T},\qquad
 S=\begin{pmatrix}
 2&0&0&0&0\\0&2&0&0&0\\0&0&2&0&0\\
 -1&0&-3&2&6\\0&-6&-2&8&6
 \end{pmatrix},\qquad
 c=(0,6,-3,2,6).
\]
The transfer sums the compatible inner words for each outer word.
For the cap sum the product of orbit size and number of unused
colours, divided by 24. A two-colour pattern has 12 labellings,
all others 24. The checker recomputes these entries.

Write \(S^jb=2^j(2,1,0,r_j,s_j)^{\mathsf T}\), so
\[
 \begin{pmatrix}r_j\\s_j\\1\end{pmatrix}
 =T^j\begin{pmatrix}0\\1\\1\end{pmatrix},\qquad
 T=\begin{pmatrix}1&3&-1\\4&3&-3\\0&0&1\end{pmatrix},\qquad
 t=cS^jb=2^{j+1}u_j,\qquad u_j=3+r_j+3s_j .
\]
The colouring gives positivity and (1) gives the valuation of
\(R_v\). Modulo two the pair \((r_j,s_j)\) cycles through
\(01,00,11,10\), so \(u_j\) is odd for \(j=1,2\bmod4\).
Direct multiplication gives \(T^4\equiv I+2E_{13}\pmod4\).
Since \(E_{13}^2=0\), squaring repeatedly gives
\[
 T^{2^{a+1}}\equiv I+2^a E_{13}\pmod{2^{a+1}}\quad(a\ge1).
\]
Indeed the error in the square coming from the previous modulus
has an extra factor of two, since the current power is the identity
modulo two. Thus increasing \(j\) by \(2^{a+1}\) adds \(2^a\)
to \(u_j\) modulo \(2^{a+1}\). Of the two lifts of each class
divisible by \(2^a\) exactly one remains divisible by \(2^{a+1}\).
Starting with the two even classes modulo four proves the claim.
\(\square\)

**Corollary (Simultaneous fixed precision).**
The [bounded modification construction](PAIRING_PLANAR.md#why-fixed-powers-of-three-and-five-can-miss-all-the-tests)
works with \(30^l\) in place of \(15^l\) for any \(l\ge1\).
In particular, on four-colourable internally six-connected spheres
one can have simultaneous vanishing modulo \(30^l\) of \(t\), all
\(N_v,S_{vw},R_v,R_{vw}\) and all nonspanning \(z_D\).

**Proof.**
The gcd of all 25 entries of the integral transfer of the word
\(W=\mathrm{CSDABCDAAAAD}\) there is \(30720=2^{11}\cdot15\).
Hence every entry of its \(a\)-th power is divisible by
\(2^{11a}15^a\). As before one untouched disk suffices after
modifications involving at most a prescribed number of vertices.
Take \(a=l+1\) to absorb normalization by 24 and allow at least
two modified vertices for the incidence applications.
\(\square\)

## Reproduction and remaining question

Run the [checker](replay/check_pairing_dyadic.py) from the root with
CPython 3.12.3 and the standard library, including the
[earlier transfer routines](replay/check_pairing_planar.py).

~~~sh
python3 -B research/combinatorics/replay/check_pairing_dyadic.py
~~~

The smaller-graph hypothesis supplies strict positivity on several
boundary patterns but the parity and size restrictions still allow
positive entries. One remaining target is an upper bound
\(v_2(R_v)<n-5\) for even one vertex of degree five or six,
proved independently of \(t>0\). The tubes rule out bounds of the
form \(v_2(R_v)\le n/6+C\) with an absolute constant \(C\).
