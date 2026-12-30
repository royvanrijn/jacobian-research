# How many alternating cycles does a parity repair need?

The [marked reduction](KEMPE_PARITY.md#the-induction-needs-only-two-adjacent-odd-cycles)
leaves just two odd cycles. Their number does not bound the number of
disjoint alternating cycles needed to repair them. The polynomial below
vanishes to order two on a 29-vertex sphere triangulation. It comes from
two copies of a smaller triangulation on which every single-cycle repair
takes the same turn at one end of the marked edge.

Let \(G\) be a simple sphere triangulation of order at least four, \(H\)
its cubic dual, \(M\) a perfect matching of \(H\) and \(e\in M\). Call a
perfect matching \(P\) **good** if every cycle of \(H-P\) is even. Write
\(c\) for the number of cycles, ignoring isolated vertices. Work over
\(\mathbb Z[z]\) with
\[
 Z_M(z)=\sum_{P:\ e\notin P} z^{c(M\triangle P)}
          \prod_{C\text{ cycle of }H-P}(1+(-1)^{|C|}),
\]
where the sum is over perfect matchings. The product counts ways to colour
\(P\) red and alternate blue and green around the remaining cycles. Thus
\([z]Z_M>0\) is exactly the marked one-cycle assertion for this input.
For nonzero \(Z_M\) its least exponent is the minimum number of
disjoint difference cycles over good matchings avoiding \(e\). No claim about shortest sequences of overlapping
exchanges is intended.

**Theorem (Unbounded disjoint repairs).**
For every \(k\ge1\) there is such a \(G\) on \(26k+3\) vertices with
\(52k+2\) dual vertices, where \(e\) joins the only two odd cycles of
\(H-M\) and
\[
 \operatorname{ord}_{z=0} Z_M=k+1
   =\min_{P\ {\rm good}} c(M\triangle P).
\]
In particular, allowing \(P\) to retain \(e\) gives the same minimum.
At \(k=1\) the polynomial is
\[
 \boxed{640z^2+592z^3+64z^4}.
\]
All these starting matchings arise from colourings of the contraction of the
primal marked edge. The construction uses separating triangles through
that edge. A [second construction](#linear-growth-with-every-triangle-facial)
has minimum degree five and every triangle facial. Its least exponents
are \(k+1\) when the repair drops the mark and \(k\) when it retains it.
Neither proof uses the Four Colour Theorem.

## A two-by-two recurrence

Write \(uv\) for the primal edge dual to \(e\). Order its two incident
faces as left and right. In a face \(uvt\), a matching \(P\) avoiding
\(e\) must take the dual of \(ut\) or \(vt\), called turn 0 or 1
respectively. Define
\[
 T_{ij}=\sum_{\substack{\text{Tait colourings with }e\text{ blue}\\
                      \text{red matching }P\text{ taking turns }i,j}}
             z^{c(M\triangle P)-1}.
\]
We have \(Z_M=2z\,\mathbf1^{\mathsf T}T\mathbf1\) for
\(\mathbf1=(1,1)^{\mathsf T}\). Fixing blue on \(e\) halves the count
by blue-green symmetry. Removing the factor \(z\) sets aside the cycle
through \(e\).

**Lemma (Gluing along a marked face).**
Glue the right face of one triangulation to the left face of a second
along their boundaries, removing the two open triangles. Match the
ordered pairs \(u,v\) in order, and use that order on both remaining
faces. The new table is \(T_1T_2\). Reversing the order of the two faces
transposes a table. Relabelling \(u,v\) exchanges both rows and columns,
giving \(JTJ\) with \(J=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\).
The hypothesis about the two odd cycles persists.

**Proof.**
The glued complex is a simple triangulated sphere since the intersection
is exactly a triangle boundary. In the dual, delete the two face vertices
and reconnect their three pairs of ends. Both starting matchings take the
edge dual to \(uv\), so they join to a matching. The two odd cycles opened
at the deleted vertices splice into one even cycle of length the sum of
their lengths minus two. The other odd cycle of each copy survives, and
the new edge dual to \(uv\) joins them.

Each side of the three-edge cut has odd order. Each colour class of a
Tait colouring is a perfect matching, hence meets the cut an odd number
of times. The three colours therefore occur once each. Reinstating the
deleted vertices gives a bijection with pairs of colourings agreeing on
the cut. With \(e\) blue, agreement is precisely equality of the red
turns. The two difference cycles through \(e\) splice into one, while
every other difference cycle stays in its copy. The exponents in \(T\)
therefore add. The other table operations follow from their labels.
\(\square\)

For comparison, put
\[
 R_M=\sum_{P\ {\rm good},\ e\in P}2^{c(H-P)} z^{c(M\triangle P)}.
\]
Here the cut has red on \(e\) and there are two orders for the other
colours. They occur equally often at each power by colour symmetry.
No difference cycle crosses this cut. Thus \(R_{\rm glued}=R_1R_2/2\).

## The 16-vertex block

The following data and the recurrence prove the theorem. Read each digit
as a hexadecimal vertex label. The faces, numbered from zero in reading
order, are

~~~text
012 013 124 025 035 136 147 248 258 359 36a 16b 17b 478
589 39a 6ac 6bd 7be 789 9af acf 6cd bde 79e 9ef cdf def
~~~

Take \(u=6,\ v=\mathtt d\) and third vertices
\(\mathtt b,\mathtt c\) in left and right order. The vertex colours
in order \(0,\ldots,\mathtt f\) are
\[
              0122010230133012 .
\]
Only \(uv\) is improper. Use the low bit \(x\), taking the duals of
equal-bit edges for \(M\). Each face has just one such edge.
The face list has 42 edges, each twice, with connected graph and one
cycle at every vertex link. It gives a closed connected surface of Euler
characteristic two, hence a sphere. In decimal **face indices** the marked
edge is \(17,22\) and the complement cycles are

~~~text
 6 12 18 24 25 27 23 17 11  5  1  0  2
 3  4  9 14 19 13  7  8
22 26 21 20 15 10 16
~~~

The block has 96 perfect matchings, 38 good. Its counts are
\[
 T=\begin{pmatrix}
 12z+2z^2&2+2z\\
 4z&8+6z
 \end{pmatrix},\qquad R=24z+12z^2.                       \tag{1}
\]
Here is a finite recurrence to reproduce (1). For a set \(S\) of
unpaired face indices start with the empty matching at \(S=\varnothing\).
Otherwise take \(i=\min S\) and, for each \(j\in S\) sharing an edge
with \(i\), adjoin \(ij\) to each output for \(S-\{i,j\}\).
The mate of \(i\) determines the branch uniquely. Start with all 28
indices. Discard a matching if a complementary cycle is odd. For each
survivor with \(h\) complementary cycles and \(q\) difference cycles,
add \(2^h z^q\) to \(R\) if it takes \(e\), and otherwise
\(2^{h-1}z^{q-1}\) to the indicated entry of \(T\).
The [exact checker](replay/check_repair_polynomial.py) implements the
recurrence and a second calculation below.

## Why the first coefficient vanishes

The first column of \(T\) has zero constant term. Thus a repair by a
single cycle must take turn 1 on the right, although both turns occur
on the left. Glue two right faces interchanging \(u,v\). In local labels
the two right turns have to be opposite. One copy therefore needs
at least one additional cycle.

More explicitly, keep the first copy's order of \(u,v\) on the outside.
The second copy has its faces reversed and its endpoints exchanged.
The table of the pair is
\[
 B=TJT^{\mathsf T}J
   =z\begin{pmatrix}104&48\\64&104\end{pmatrix}+O(z^2).
\]
Its complementary cycle lengths for \(M\) are \(8,8,12,13,13\).
From the two column sums of \(T\) we get
\[
 2z\,\mathbf1^{\mathsf T} B\mathbf1
 =4z(16z+2z^2)(10+8z)=640z^2+592z^3+64z^4.
\]
Gluing in the same order instead gives \(TT^{\mathsf T}\), with
\([z]Z_M=200\). The choice of identification matters.

Now glue \(k\) pairs in order. All seams contain \(uv\). The original
vertex words agree on each seam since \(u,v\) both have colour 0 and
both third vertices have colour 3. Thus there is a proper colouring
after contraction, giving exactly the indicated starting matching.
The order is \(16+(2k-1)13=26k+3\). The two polynomials are
\[
 Z_M=2z\,\mathbf1^{\mathsf T} B^k\mathbf1,\qquad
 R_M=2(12z+6z^2)^{2k}.
\]
The coefficient matrix of \(z\) in \(B\) is strictly positive.
Consequently the least exponents are \(k+1\) and \(2k\) respectively.
This proves the theorem. \(\square\)

## A determinant coefficient for the joint weight

[Baldridge, Lowrance and McCarty, Theorem 2 and Proposition 3](https://arxiv.org/pdf/1812.10346v2#page=4)
identify the complementary weight with the 2-factor polynomial of
\((H,P)\) at 1. Their Theorem 6 sums over perfect matchings without
recording distance from \(M\). In fact \(Z_M(1)\) counts two thirds
of all labelled Tait colourings by symmetry of the colour at \(e\).

[Kenyon, §§3.2–3.3, equation (2) and Theorem 2](https://arxiv.org/pdf/1105.4158v2#page=5)
gives the planar double-dimer Pfaffian product and a quaternion
determinant with monodromy traces. The latter is stated for bipartite
graphs, with a nonbipartite extension on pp. 7–8 requiring zero trace
around odd loops. Our defective starts have odd cycles.
We use two specializations of an ordinary planar matching determinant
and extract a common coefficient. For a related expansion of powers
of Pfaffians in terms of cycles see
[Matsumoto, Theorem 2.5 and Lemma 2.6](https://arxiv.org/pdf/math/0411277v2#page=6).
The argument below derives the required weights directly.

**Proposition (Joint coefficient).**
Use commuting edge variables \(y_f\), with \(y^S=\prod_{f\in S}y_f\).
Let \(D(y)=\sum_N y^N\) over all perfect matchings and
\(D_F=D(y)|_{y_m=1\ (m\in M)}\), where \(F=E(H)-M\). Then
\[
 Z_M(z)=[y^{E(H)}]\ D(y)^2
            \prod_{m\in M-\{e\}}(1+y_m)\,D_F^z.               \tag{2}
\]
In a plane embedding take the skew weighted adjacency matrix \(K(y)\)
oriented with an odd number of clockwise edges on each bounded face.
Write \(K_F\) for the same specialization. The two powers in (2) are
\(\det K(y)\) and \((\det K_F)^{z/2}\). For the linear coefficient
replace the last power by \(\tfrac12\log\det K_F\).
These operations are formal over \(\mathbb Q[z]\) since \(D_F(0)=1\).

**Proof.**
First let \(z\) be a positive integer. The two matchings from \(D^2\)
must be disjoint for their term to survive. They leave exactly one
edge at every vertex, making a matching \(P\). The two matchings
partition \(H-P\) in precisely the number of ordered ways in the
complementary weight. The factors \(1+y_m\) must supply exactly \(P\cap M\), so
\(e\notin P\).

Each of the \(z\) further matching choices contributes its edges off
\(M\). At the ends of each \(m\in M\) this choice covers both ends
off \(M\) or neither. Since these contributions must partition \(P-M\),
the two \(P\)-edges at an active \(m\in M-P\) must come from the same
choice. This propagates all the way around each alternating cycle.
Conversely assign any of the \(z\) choices to each cycle independently,
flipping exactly its assigned cycles from \(M\) in each choice. This fills
the remaining variables once each. The weight is \(z^{c(M\triangle P)}\).
Each fixed monomial coefficient in the binomial expansion is polynomial
in \(z\), proving (2) formally. This part works on any simple cubic graph.

For the determinant version, orient all edges except those dual to a
spanning tree rooted at the outer face. Process leaves first, orienting
the parent edge to enforce the required parity. On a simple alternating
cycle of two matchings, the strictly interior vertices are paired
internally and hence even in number. Summing clockwise counts on the
inside faces counts each interior edge once. Euler's disk formula gives
an odd clockwise count on the cycle itself. In the Pfaffian expansion,
switching the matching on that cycle changes the term sign by minus
the product of the traversal signs around it. Indeed, order the cycle
vertices first in cyclic order and the switch rotates their list by one.
Thus the sign is unchanged. All matching terms have the same sign,
and squaring the Pfaffian gives the claimed determinant. \(\square\)

Formula (2) still asks for a coefficient in many variables. The small
matrix recurrence gives more information at separating triangles,
where it keeps the boundary turns and their costs together.

## A failure without separating triangles

**Proposition (Incompatible choices at a quadrilateral).**
There is a simple 31-vertex sphere triangulation with every triangle
facial and a marked matching as above such that
\[
 Z_M=2672z^2+7536z^3+6656z^4+2512z^5+272z^6.
\]
Here \([z]R_M=448\), so keeping \(e\) does permit a one-cycle repair.

**Proof.**
Use digits \(0,\ldots,9,\mathtt a,\ldots,\mathtt u\) for vertices
0 through 30. The two disks have the following faces, one disk per
pair of lines.

~~~text
124 025 036 137 148 249 25a 056 36a 37a 178 48b 49b 29c
2ac 56a 7ad 78e 8bf 9bg 9cg acd 7de 8ef bfg cdg def dfg

hij 3hi 2ij hjk 3hk 3il 2im 2jk 03k 3ln ilo imo 2mp 02k 3nq lnr
lor mos mpt 12p 13q nqu nru ors mst ptu 1pq pqu rsu stu
~~~

Use \(uv=12\) and vertex colours \(1002120323102013101233200311312\).
Again only \(uv\) is improper and \(M\) comes from the low bit.
The surface test above gives a sphere, and checking all adjacent
triples gives exactly the listed faces. The complementary lengths are
\(8,25,25\), with one end of \(e\) on each 25-cycle.

Number the dual edges across the disk boundary \(0,1,2,3\) in order
of the primal edges \(12,13,30,02\). Here \(M\) takes 0 and 1.
A perfect matching avoiding edge 0 uses an even number of the other
three across this cut, since each side has even order. For each
possibility the table counts internal matchings covering precisely
the vertices left after the indicated boundary choices.

| Side | Boundary taken | Total | All closed complementary cycles even | No closed difference cycle | Both |
|---|---|---:|---:|---:|---:|
| First | none | 72 | 48 | 8 | 0 |
| First | 1,2 | 31 | 23 | 9 | 7 |
| First | 1,3 | 23 | 16 | 9 | 7 |
| First | 2,3 | 12 | 7 | 8 | 6 |
| Second | none | 66 | 46 | 19 | 12 |
| Second | 1,2 | 38 | 21 | 8 | 0 |
| Second | 1,3 | 34 | 15 | 8 | 0 |
| Second | 2,3 | 54 | 24 | 11 | 0 |

Use the same least-index recurrence with the boundary mates already
removed. Test degree-two components of the internal complement and of
the internal symmetric difference, leaving paths unchecked. Each column
test separately permits every boundary pattern on both sides. A global
one-cycle repair needs both tests, since its only difference cycle uses
edge 0. No row on the first side passes both with the same boundary
as a passing row on the second. This proves vanishing of the linear
coefficient using only 330 local choices. Applying the full recurrence
to the 58 faces gives 10,642 matchings, 3,630 good, and the displayed
polynomial. \(\square\)

## A recurrence across a quadrilateral

To recover both full polynomials across a four-edge cut with distinct
ends on each side, retain the following data for each side. Let \(S\)
be the subset taken by \(P\), and \(I\) that taken by \(M\).

* Match internally the vertices left after removing the ends of \(S\).
  The internal complement has paths pairing the ports outside \(S\).
  Record these pairs and the parity of the number of vertices of each
  path. Discard any odd closed cycle and multiply by 2 per even cycle.
* The internal difference has paths pairing \(I\triangle S\). Record
  their pairs and multiply by \(z\) per closed cycle. Ignore isolates.

Sum weights for identical data. Multiply entries on opposite sides
with identical \(S\). Superpose the two complementary pairings, counting
a repeated pair as one cycle. Each resulting cycle has length parity
the sum of its path parities, since these paths partition its vertices.
Multiply by zero for an odd cycle and 2 for an even one. Independently
superpose the two difference pairings and multiply by \(z\) per cycle.
Sum into \(Z_M\) if the marked cut edge lies outside \(S\), and \(R_M\)
otherwise. This is exact because each matching restricts uniquely and
the two path systems account for precisely the cycles meeting the cut.
It recovers both polynomials of the 31-vertex graph from its two disks.

**Proposition (Minimum degree five).**
A 68-vertex simple sphere triangulation of minimum degree five, with
every triangle facial, has a marked start with complementary lengths
\(28,51,53\) and
\[
           Z_M=486264z^2+O(z^3),\qquad R_M=36056z+O(z^2).
\]

**Proof.**
Use the 132 faces in `LARGE` in the [checker](replay/check_repair_polynomial.py),
each label given by two decimal digits. The first of `WORDS_68` gives
the vertex colours, again using the low bit. Its only improper edge is
\(1\,3\). The surface, degree, triangle and marked-cycle tests are the
same as above, checking also the minimum number of neighbours.
Take the cut in order around \(1,3,16,10\), with \(I=\{0,1\}\).
One side consists of faces 0–29 and 60–95, indexed from zero. For
\(S=\varnothing,\{1,2\},\{1,3\},\{2,3\}\), respectively, the counts
passing both local tests are
\[
       (0,50,34,68)\qquad\text{and}\qquad(32,0,0,0).
\]
Thus the same incompatibility applies. Running the pairing recurrence
on all eight even subsets gives the stated coefficients. \(\square\)

## Linear growth with every triangle facial

**Theorem (Two chains of disks).**
For every \(k\ge1\) there is a simple sphere triangulation of order
\(56k+3\), and another of order \(130k+3\) with minimum degree five,
both with no separating triangle and a contraction start satisfying
\[
           \operatorname{ord}_0 Z_M=k+1,\qquad
           \operatorname{ord}_0 R_M=k .
\]

**Proof.**
Use either example of order \(n=31,68\). Delete the marked primal
edge and its two incident faces. The disk \(D\) has two opposite terminals
of bit 0 and two opposite vertices of bit 1. In that order the labels are
\((1,2,4,25)\) or \((1,3,0,26)\) in decimal. There is no boundary
diagonal. A chain of \(k\) copies with terminals \(a,b\)
has boundary paths \(a\,s_0\,b,\ a\,s_k\,b\). Copy \(i\) goes between
\(a\,s_{i-1}\,b\) and \(a\,s_i\,b\), identifying only consecutive paths
and the common terminals. Use the specified four labels in the roles of
\(a,b,s_{i-1},s_i\).

Take the plane graph with three paths \(s\,u\,t,\ s\,w\,t,\ s\,v\,t\)
between \(s,t\). Insert \(uv\) into the quadrilateral using \(u,v\).
Fill the other two quadrilaterals by chains with terminals \(u,w\) and
\(w,v\), both with \(s_0=s,\ s_k=t\). The two chains have distinct
intermediate vertices. The order is \(5+2(k-1+(n-4)k)=2(n-3)k+3\).
Gluing along the indicated paths fills the faces by triangulated disks.
There are no chords of a copy's boundary and no edges between interiors
of distinct copies. A triangle containing an interior vertex therefore
lies in its copy. On the remaining vertices all edges except \(uv\) go
between terminals and path middles. Only \(s,t\) are common neighbours
of \(u,v\). This proves simplicity and the triangle assertion.
For the larger block only the terminals lose a neighbour on deletion. At \(u,v\) the new
edge restores that neighbour, and at \(w\) the two chains share only
\(s,t\) among its neighbours. Hence degree at least five persists.
Vertex 2, interior to each larger disk, still has degree five.

Use the following words at order 31 and `WORDS_68` in the same order
at 68. Each word is proper on \(D\), with the same four boundary
colours in either example. The last two are also proper with the
terminal edge restored.

| Word | Vertex colours | Colours at \((1,2,4,\mathtt p)\) |
|---|---|---|
| \(A\) | `1002320121302031301233200311312` | \(0,0,3,3\) |
| \(B\) | `0011323310022120303230031322310` | \(0,1,3,3\) |
| \(C\) | `0021312211300102320132133320201` | \(0,2,3,3\) |

Start with \(A\) throughout, which has the original low bit. Only
\(uv\) is improper. In the dual of each copy the two odd cycles have
each lost one vertex, leaving two paths of even order, one joining the
two incidences on each terminal-to-terminal boundary path. The even
cycle remains. Consecutive paths close in pairs to even cycles. At
each of \(s,t\) two outer paths join through the new triangular face
into an odd cycle. These are the only odd cycles, joined by the
marked dual edge \(e\).

To bound any good \(P\), integrate its Tait colouring to a proper
vertex colouring with \(P\) the equal-low-bit edges. Suppose the
terminals of a chain have different low bits. In each copy restore
the terminal edge and its faces. This gives a proper colouring of
the original block, with the restored edge outside its red matching.
There must be a difference cycle besides the one through the restored
edge. It avoids both restored face vertices, so it remains internal
to the copy. Thus the chain forces at least \(k\) distinct cycles.
If \(e\notin P\), at least one of the two chains has this property,
and the cycle through \(e\) is additional.

If \(e\in P\), the colours at \(u,v\) are different with equal low
bits. Again some chain has different terminal colours. When their low
bits agree, every middle vertex of its paths is adjacent to both and
must have opposite low bit. There are then no difference edges through
the boundary. Restoring the terminal edge gives a good matching which
must differ from the defective one, hence gives an internal cycle in
every copy. This proves the second lower bound too.

For equality, use \(A\) on the first chain and \(B\) or \(C\) on the
second. Both assignments are proper on the whole sphere. On the
restored block the low bits of \(B,C\) give respectively
two difference cycles with the mark used and one with the mark
retained in the matching. For \(B\), removing the two restored faces
opens the marked cycle into one path between the two sides. Those
paths concatenate and close through \(e\). For \(C\) the single cycle
is internal. The first chain adds no difference edges. These are
exactly \(k+1\) and \(k\) cycles. \(\square\)

## Both coordinates of one contraction

**Corollary (Exact costs for both projections).**
For either chain construction with \(k=2m,\ m\ge1\), one contraction
colouring has two admissible binary coordinates. For each of them
\[
           \operatorname{ord}_0 Z_M=m+1,\qquad
           \operatorname{ord}_0 R_M=2m .
\]

**Proof.**
Use the same interchange of colour names as in the
[two-coordinate construction](KEMPE_EXCHANGE.md#changing-the-binary-coordinate-can-still-fail).
In each chain of length \(2m\), \(m\ge1\), use \(A\)
on the first \(m\) copies and interchange colours 1 and 2 in \(A\)
on the rest. The boundaries still agree. Only the low and high bits
separate 0 and 3, as needed at the two new faces. For either choice,
\(m\) copies in each chain have exactly the original bit. The same
internal-cycle argument gives at least \(m\) cycles for every good
matching, at least \(m+1\) if it avoids \(e\). Hence neither start is
good, so the [marked reduction](KEMPE_PARITY.md#the-induction-needs-only-two-adjacent-odd-cycles)
gives the two odd cycles for each start.

To sharpen the bound when the mark is retained, read the chosen
coordinate as the low bit, exchanging digits 1 and 2 globally if needed.
In each chain half the copies now have the original starting word
and half have the interchanged word. On a restored block the latter
also gives a defective matching. The complementary lengths are
\(4,11,11,32\) at order 31 and \(8,8,11,21,22,22,40\) at order 68.
The mark joins the odd cycles in both cases. If the repaired bit at
\(w\) differs from the common bit at \(u,v\), each chain forces \(m\)
internal cycles. Otherwise there is a chain with different terminal
colours of equal low bit, and all \(2m\) copies force internal cycles.

For sharpness, leave the first chain unchanged. On the second chain
use \(B\) for the original copies and the first word of `HIGH_31` or
`HIGH_68` for the interchanged copies. These extra words have the same
boundary as \(B\), but just the one difference cycle through the
restored mark. The concatenation therefore gives \(m+1\) cycles.
To retain the mark use \(C\) and the corresponding second word instead.
They have the boundary of \(C\) and one internal cycle each, giving
\(2m\). The [checker](replay/check_repair_polynomial.py) verifies the
restored-block counts and words. \(\square\)

## Verification and scope

Run from the repository root with CPython 3.12.3, standard library.

~~~sh
python3 -B research/combinatorics/replay/check_repair_polynomial.py
~~~

The exact inputs are in the [checker](replay/check_repair_polynomial.py).
The blocks were found by searching duals generated with plantri 5.8
and combining pieces. The finite proof uses the supplied faces and colour words.
No claim of minimality or census coverage is made.

The checker verifies the surface and matching hypotheses and enumerates
all dual perfect matchings on the specified examples of orders 16, 29
and 31. A separate computation fixes colours 0 and 1
at \(u,v\) and extends in vertex order by every colour absent on earlier
neighbours. With blue difference 1 and red difference 2 (binary XOR),
these extensions are in bijection with Tait colourings having \(e\) blue,
by [integration on the sphere](KEMPE_PARITY.md#the-binary-codes-on-the-two-sides).
The third vertices' low bits give the turns. If \(b\) is the low bit of
an extension, the cut of \(x+b\) is dual to \(M\triangle P\). Its two
bit classes have \(c(M\triangle P)+1\) connected components in total,
including isolated vertices. Indeed the disjoint dual circles divide
the sphere into that many regions. Faces of the dual in each region
are connected by crossing edges away from the circles, as seen by
taking a path avoiding dual vertices. Thus the primal count uses the
component total minus two for the exponent of \(T\).

Both methods agree entry by entry on the block and the two identifications
of the pair, as well as on the 31-vertex graph. The swapped pair has 481
good matchings among 3,216. The unswapped control has 482 among 3,216.
The checker also reproduces the local quadrilateral counts and checks
the chain words. At order 68 it uses the four-edge recurrence on
all boundary subsets of even size. It also checks the assembled chains
at \(k=1,2,4\) and both mixed projections at \(k=2,4\).
The unbounded statements follow by the gluing proofs. These are internal checks only.

The examples refute the universal marked assertion for fixed starts.
The [eight trapped examples](KEMPE_PARITY.md#one-cycle-as-a-binary-code-test)
retain their proved repairs. A catalogue-free induction could still choose
the contraction or the colouring, or use a different repair. The minimum-degree-five
family still has separating quadrilaterals. It leaves open the
[restricted degree-five deletion argument](KEMPE_PARITY.md#what-would-finish-a-direct-proof).
