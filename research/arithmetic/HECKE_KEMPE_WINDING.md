# Escaping a Kempe class with two consecutive short cuts

A trapped class admits no sequence of Kempe changes that frees a colour
on the boundary. In the case below we can specify a successful sum of
three binary cuts **before** solving for the second bit. The sum changes
the first bit at just two vertices. In the graph of equal first bits this
replaces a path of length two by another path of length two, with the
opposite effect on boundary parity.

This is a sufficient condition of unrestricted graph order. It does not
cover every trapped class or even every class of size twenty. We assume
the rim order, the word rules and the upper bound on class size explicitly.
No Four Colour Theorem or arithmetic existence theorem is used.

## The cycle and the statement

Let \(D\) be a finite simple triangulation of a closed disk with boundary
\(r_0r_1r_2r_3r_4\). Cone off its boundary with \(v\) to obtain the sphere
triangulation \(G\). A bit on vertices denotes its edge cut modulo
complementation. All sums are binary. See
[Three binary cuts escape a Kempe class](HECKE_KEMPE_CUTS.md) for the
common-cut argument and the lower bound on length.

Take ten proper four-colourings \(X_j\) of \(D\), with \(j\) modulo ten.
Starting at \(r_{j\bmod 5}\), the rim reads \(a b a c d\) in the positive
direction in \(X_j\). Write \(w_j=X_j(t)\) for the word at a vertex \(t\).
Require the following at every vertex, including across the cyclic join.
\[
 w_j=c\ \Longleftrightarrow\ w_{j-1}=d,\qquad
 (w_{j-1},w_j)\ne(b,b),\qquad
 w_j=d\ \Longleftrightarrow\ w_{j+5}=d .
\]
Define
\[
 A_j=[w_j\in\{b,d\}],\quad B_j=[w_j\in\{b,c\}],\quad
 L_{2j}=A_j,\quad L_{2j-1}=B_j,\quad R_j=A_j+B_{j+1}.
\]
Thus \(X_j=(A_j,B_j)\) up to naming colours. Require that each
\(Y_j=(A_j,B_{j+1})\) is proper too. Consecutive members of
\(X_0,Y_0,X_1,Y_1,\ldots,X_9,Y_9\) share a cut, hence belong to one
Kempe class \(K\). Count colourings up to global permutation.

Put \(S_i=\{t:w_i\ne w_{i+5}\}\), with \(i\) modulo five. These sets
avoid the rim. Only \(a,b\) can be exchanged, so
\[
 {\bf1}_{S_i}=A_i+A_{i+5}=B_i+B_{i+5},\qquad
 R_i+R_{i+5}={\bf1}_{S_i}+{\bf1}_{S_{i+1}}.                    \tag{1}
\]
The length of the *boundary of a set* is the number of edges in its
cut \(\delta S_i\). Call an index short if this number is at most eight.
The *length of a sum* counts cuts taken from members of \(K\).

**Theorem (Consecutive short cuts).**
Assume the cycle and word rules above, interior minimum degree at least
five and \(|K|\le20\). Let \(d>0\) count the indices \(i\) with \(i,i+1\)
both short. Then \(K\) has exactly twenty members and is trapped.
There are at least \(2d\) distinct first cuts on \(D\) of minimum length
three extending to four-colourings of \(G\). Each specified cut has
exactly one lift as a first cut and the lift lies in exactly two
full colouring planes on \(G\). Planes from different cuts need not be distinct.

Equivalently, in this setting the three word rules can be replaced
by two conditions on cuts. The twenty \(L_t\) must be distinct and
\(A_j+B_j=A_{j+5}+B_{j+5}\) for each \(j\). The rim convention,
properness, size bound and short pair remain in force.

For each consecutive pair, start numbering there and choose between
the two phases five steps apart so the unique alternating vertex starts
with \(a\). The two cuts to use are
\[
                 L_4+R_0+R_5,\qquad L_7+R_0+R_5.             \tag{2}
\]
In particular three short indices anywhere suffice, since no three
vertices of a pentagon are independent.

## Recognizing the cycle from its shared cuts

Keep the rim convention and properness of the displayed \(X_j,Y_j\).
For this argument assume the alternative cut conditions in the theorem.
Write \(Z_j=A_j+B_j\), which is the indicator of \(c,d\). Equality of
\(Z_j,Z_{j+5}\) as cuts means equality of their vertex bits, since
they agree on the rim.

For any cut \(q\) in the class, let \(F_q\) keep the vertices of \(D\)
and just the edges whose endpoints have equal \(q\). If it has \(k\)
components, exactly \(2^{k-2}\) colouring planes contain \(q\). Indeed,
a second bit alternates on each component, giving \(2^k\) choices.
Adding a constant or adding \(q\) preserves the plane, and these are
the only identifications. Every such plane lies in \(K\) by the
common-cut argument. This count works under either set of hypotheses.

The cuts \(L_t\) change four times round the rim, whereas \(Z_j,R_j\)
change twice. At position \(t\), starting with \(X_0\) at zero, the two
four-change cuts are \(L_{t-1},L_t\). Their distinctness around the
cycle gives twenty distinct planes. The size bound makes the list
exhaustive. Thus each \(L_t\) occurs twice and \(F_{L_t}\) has three
components.

For \(A_j\), the two rim vertices of colour \(a\) in \(X_j\) have
different \(B_{j+1}\) and equal \(B_j\). Hence they lie in different
zero components, since the sum of those two second bits is constant
on components. The entire one side is connected. For \(B_{j+1}\) the
same conclusion holds using the two rim vertices of colour \(a\) in
\(X_{j+1}\), which have different \(A_j\) and equal \(A_{j+1}\).
Reading the second bits on the connected one sides at the rim now
determines them everywhere on those sides.
\[
 A_j=1\ \Longrightarrow\ (B_{j+1}=1\ \Longleftrightarrow\ w_j=d),
 \qquad
 B_{j+1}=1\ \Longrightarrow\ (A_j=1\ \Longleftrightarrow\ w_{j+1}=c).
\]
In particular \(w_j=d\) iff \(w_{j+1}=c\), and consecutive \(b\)'s
are impossible.

The slots occupied by \(c,d\) repeat after five steps by equality of
the \(Z\)'s. Unless all slots are occupied, each run must start with
\(d\) and consist of pairs \(dc\). This forces the individual letters
there to repeat after five steps. The only possible exception is a
vertex alternating \(c,d\) throughout the cycle.

Suppose such a vertex exists. On the rim only \(Z_j,Z_{j+5}\) and
\(R_{j+2},R_{j+7}\) match the cut \(Z_j\) for \(0\le j<5\). The latter
two indicators are zero at the exception, whereas \(Z_j\) is one
there, and all four indicators agree on the rim. Thus \(Z_j\) occurs
in just two planes, so \(F_{Z_j}\) has three components. Changing
\(X_j\) to \(X_{j+5}\) can only interchange \(a,b\) or \(c,d\) on
whole components, with no change on components meeting the rim.
There is just one component available away from the rim, and the
exception uses it on the \(c,d\) side. Hence no \(a,b\) slot anywhere
changes after five steps, for any \(j\).

Every nonexceptional word is now five-periodic. A nonexceptional
neighbour of the exception would have to use \(a,b\) throughout, to
avoid both \(c,d\) at positions five apart. In the two intermediate
states \(Y_j,Y_{j+5}\) the exceptional vertex takes \(00,11\) in some
order. Its neighbour takes the same pair of bits at both times and
must therefore have unequal bits. On an \(a,b\) word these bits record
\(b\) at positions \(j,j+1\), forcing alternation of period five,
which is impossible. All neighbours would then be exceptional, contrary
to properness on a triangle through the vertex. This proves the last
word rule.

## A parity calculation on words

Here and below the small finite calculations are part of the proof.
The [checker](hecke-slice-profiles/replay/check_kempe_winding.py) gives
the enumeration, binary elimination and reachability tests in full.

There are 268 possible words. Generate the first five letters freely,
repeat the \(c,d\) slots five steps later and try either \(a\) or \(b\)
in all remaining slots of the second half. Filter by the three rules.
Two words are compatible when they differ in colour in all twenty
states. Take all unordered triples of pairwise compatible words as
triangles and keep their incident edges and vertices. This gives
207 vertices, 965 edges and 1,040 triangles. Write \(N(w)\) for
neighbours in this complex. Every edge of the disk maps to a retained
edge, since it is in a triangle.

Write \(M(w)=\{i:w_i\ne w_{i+5},\ 0\le i<5\}\). A centre word is
\((ab)^5\) or \((ba)^5\). For each \(i\), mark the triangles containing
both a centre word and a word with \(M=\{i\}\). In the vector space
over \(\mathbb F_2\) indexed by the 965 edges, form the three-edge
boundary vector of each triangle. Also form the five-edge vector
\(b\) from the rim words \(w_j(r_s)=(abacd)_{s-j\bmod5}\),
indexing the letters from zero.

| Rows used | Triangles | Rank | Rank after adjoining \(b\) |
|---|---:|---:|---:|
| All | 1,040 | 757 | 757 |
| Unmarked for a fixed \(i\), for each of the five choices | 1,032 | 754 | 755 |

The images of the triangular faces of \(D\) sum to \(b\), since interior
edges cancel in pairs. Thus for **each** \(i\) a marked face occurs.
The centre belongs to every \(S_i\). In the phase \((ab)^5\), the
only possible adjacent words with singleton \(M=\{i\}\), in order, are

    bdcdcadcdc   cadcdcbdcd   dcbdcdcadc   cdcadcdcbd   dcdcbdcdca

Denote them by \(U_0,\ldots,U_4\). The other phase shifts each by five.
Among these five words adjacency is exactly cyclic adjacency.

## From the cut lengths to a local disk

Each \(S_i\) induces a simple planar bipartite graph, by the colours
\(a,b\) at time \(i\). For \(m=|S_i|\ge3\) it has at most \(2m-4\)
edges. This bound also holds for a disconnected graph by joining
components in a planar bipartite drawing. Consequently
\(|\delta S_i|\ge5m-2(2m-4)=m+8\). The marked face already supplies
two adjacent vertices of \(S_i\), one of which has singleton membership.
A short index therefore has exactly these two vertices, both of
degree five. In particular there is only one centre \(z\) in the disk.

Rotate to short indices 0 and 1, shifting by five if necessary so that
\(z\) has word \((ab)^5\). All five required neighbours \(u_i\) of
words \(U_i\) occur at this same \(z\). They exhaust its link, in cyclic
order up to reversal. We have
\[
 S_0=\{z,u_0\},\qquad S_1=\{z,u_1\},\qquad
 R_0+R_5={\bf1}_{\{u_0,u_1\}}.                               \tag{3}
\]

For \(i=4,0,1\) let \(p_i\) be the third vertex of the other face on
\(u_i u_{i+1}\) away from \(z\). None can be a \(u_j\), by the adjacency
table. Its word must be in \(N(U_i)\cap N(U_{i+1})\) and avoid membership
in 0 and 1. The options for \(p_4,p_0,p_1\), respectively, are

    cbabdcbabd      dcbabdcaba or dcbabdcbab      bdcbabdcba

They are pairwise distinct and off the rim. Since \(u_0,u_1\) both
have degree five, their incident faces form a disk with simple boundary
\[
                      p_0,p_4,u_4,z,u_2,p_1.                 \tag{4}
\]
The neighbours of \(u_0\) are \(p_0,p_4,u_4,z,u_1\), those of \(u_1\)
are \(p_0,p_1,u_2,z,u_0\). This only uses facial links and allows
separating triangles elsewhere.

## Components forced by the size of the class

Restrict the twenty planes to the rim, \(z\) and the five \(u_i\),
normalizing each bit to vanish at \(r_0\). They remain twenty distinct
planes and the twenty \(L_t\) are pairwise distinct there. Together
with (1) this also verifies the reverse direction of the alternative
cut conditions. More explicitly the plane at position \(t\), starting with
\(X_0\) at zero, consists of the three nonzero cuts
\(L_{t-1},L_t,L_{t-1}+L_t\), with indices modulo twenty.
Comparing these eleven-entry vectors gives the following full lists of
positions containing each indicated restriction.

| Cut | Positions |
|---|---|
| \(L_4\) | \(4,5\) |
| \(L_7\) | \(7,8\) |
| \(Z_i=A_i+B_i\), \(0\le i<5\) | \(2i,2i+10\) |

In each row the two full cuts agree by definition or (1). The bound on
\(|K|\) makes the list exhaustive. All twenty states use all four rim
colours, by the specified rim pattern and the formula for \(Y\).
Hence \(K\) is trapped and every listed \(F_q\) has three components.

In particular **each \(S_i\) is connected**. It is a nonempty union of
components on the \(a,b\) side of \(F_{Z_i}\), since \(X_{i+5}\)
exchanges \(a,b\) there and is proper. At least one component on each
side meets the rim. This leaves just one for \(S_i\).

## Where the zero paths can go

Normalize every \(L_t\) to vanish at \(r_0\). Use either of the two
triples of bits
\[
 (x,h,k)=(L_4,L_3,L_5),\qquad (x',h',k')=(1+L_7,L_6,L_8).
\]
In each triple either of the last two bits completes the first on \(D\).
Their sum is a tag constant on every component of the equal-bit graph.
Direct substitution gives the following table. Both choices for \(p_0\)
give the same row.

| Vertex | \(x h k\) | \(x' h' k'\) |
|---|---|---|
| \(r_0\) | 000 | 100 |
| \(r_1\) | 111 | 001 |
| \(r_2\) | 010 | 111 |
| \(r_3\) | 100 | 000 |
| \(r_4\) | 011 | 011 |
| \(z\) | 011 | 011 |
| \(u_0\) | 000 | 111 |
| \(u_1\) | 111 | 000 |
| \(u_2\) | 100 | 111 |
| \(u_3\) | 000 | 000 |
| \(u_4\) | 111 | 100 |
| \(p_0\) | 100 | 100 |
| \(p_1\) | 001 | 011 |
| \(p_4\) | 011 | 010 |

In each case the zero vertices form two components distinguished by tag,
and the vertices of bit one form a single component. Indeed, the total
is three and both zero tags occur on the rim. They are trees. For \(n\) vertices in the disk there are
\(2n-7\) triangular faces. Each contains exactly one equal-bit edge and
the boundary contains just one such edge. The graph therefore has
\(n-3\) edges and three components.

We need to know which side of a tree edge leads to the rim. Delete
\(u_0,u_1\) temporarily. **The zero component of \(z\) now misses the
rim in both cases.** To see this, start with the 207 words on triangles.
Discard words with membership in 0 or 1, except the three words at
\(z,u_0,u_1\). This leaves 116 words. For \(i=2\), among the 31
remaining words carrying \(i\), keep only the 16 reachable from the
centre using edges between words carrying \(i\). For \(i=4\), do the
same on the reduced list, keeping 15 out of 27. This leaves 89 words.
Both deletions are sound because an actual path in the connected
\(S_i\) maps to a walk in the corresponding word graph.

By the table, a simple zero path from \(z\) after deleting \(u_0,u_1\)
must start through \(u_3\). It cannot revisit the centre, whose word
is unique, or use either deleted word. Within the remaining words of
first bit zero, the component of \(U_3\) is the same six words for
both first bits.

    cdcadcdcbd   ababaabaaa   ababaabaab   baababaaaa   baabababaa   dcabadcaaa

None is a rim word. This proves the claimed separation. This step uses
only the two short indices. It allows arbitrary sizes for the other
three sets.

## Replacing the two paths

Use the following names to treat the two cases together. Write \(x,h,k\)
for whichever triple is chosen. Call the two rim vertices of bit one
the terminals.

| Choice | \(a_0\) | \(a_1\) | \(P\) | \(Q\) | \(H\) | \(J\) | Terminals |
|---|---|---|---|---|---|---|---|
| First | \(u_0\) | \(u_1\) | \(p_4\) | \(p_1\) | \(u_4\) | \(u_2\) | \(r_1,r_3\) |
| Second | \(u_1\) | \(u_0\) | \(p_1\) | \(p_4\) | \(u_2\) | \(u_4\) | \(r_0,r_2\) |

The inner boundary (4) reads \(p_0,P,H,z,J,Q\) up to reversal.
Before the change the only equal-bit edges through the two deleted
vertices are the zero path \(P,a_0,z\) and the one path \(p_0,a_1,J\).
Here \(P,z\) have tag zero, \(Q\) has tag one. After the deletion
\(P\) still reaches the tag-zero rim vertices, because its tree has
split and the \(z\) piece misses the rim. Also \(Q\) still reaches the
tag-one rim vertex in its own tree.

Take simple zero paths from \(P,Q\) to their first hits on the rim.
These disjoint arcs in the annulus meet its inner boundary only at
their starts. The only other zero there is \(z\), which cannot reach
the rim. Cutting the annulus along both arcs separates the inner
interval containing \(p_0\) from the one containing \(H,J\). The two
outer intervals contain one terminal each, as seen from the two rim
patterns. A path of bit one cannot meet either arc. The original one tree
has split into exactly two pieces at \(a_1\), one through \(p_0\)
and one through \(J\). Thus \(H\) belongs to the \(J\) piece and
the terminals are in different pieces.

Now flip the first bit at \(a_0,a_1\), precisely the change in (3).
The new zero path \(Q,a_1,z\) attaches the separated \(z\) tree to
the other zero tree. The new one path \(p_0,a_0,H\) reunites the two
one pieces. These are all the new equal-bit edges. The three resulting
components are again trees.

The old alternating bit \(h\) agrees at \(p_0,J\) and differs at
\(p_0,H\). Complement it on the one piece containing \(H,J\), then
extend it across the new one path. Exactly one terminal changes.
Their old second bits were different, so now they agree. Alternate
the second bit freely on the two zero trees. Give \(v\) first bit one
and second bit opposite to the common terminal bit. This is proper on
every edge. Giving \(v\) first bit zero is impossible because the rim
contains two adjacent zeros. The successful lift leaves three
components, giving \(2^{3-2}=2\) planes per cut.

Finally, hold the phase fixed at one pair. For every other pair start
at the even \(j\) in its residue class modulo five, so \(z\) again
starts with \(a\). On the same eleven vertices as before the ten
vectors
\[
 L_{2j+t}+R_j+R_{j+5}\qquad
 (j=0,2,4,6,8,\quad t=4,7)
\]
are distinct modulo constants by direct comparison. The proof applies
to the \(2d\) vectors from short pairs. Every edge of the disk is on
a triangle, so the two-cut lower bound for trapped classes makes each
length exactly three. This proves the theorem. \(\square\)

## Scope and replay

The proof isolates a smaller issue for larger classes. For an indicated
short pair it suffices to know that \(S_2,S_4\) are connected and that
the two first bits have three equal-bit components each, in the chosen
phase. The calculation of paths and the two lifts then works without
the bound on class size. Minimality still uses trapping. We have no
argument forcing those conditions or a short pair in general.

Run from the root with CPython 3.12.3, standard library only.

    python3 -B research/arithmetic/hecke-slice-profiles/replay/check_kempe_winding.py

The checker also recovers the labelled cycles from the earlier edge and
seed data, checks the hypotheses and solves the full equations on both
lifts of every guaranteed cut. At orders 67 and 81 all five lengths
are eight, giving ten distinct first cuts. At order 87 the lengths are
\(8,8,8,8,14\), giving six. The earlier exhaustive count gives ten
successful cuts of length three there. The guarantee need not exhaust
the possible escapes. For the other graphs the earlier finite statements
remain separate. All checks here are internal.

The trapped classes and examples come from Michael Amor Righi,
[A planar triangulation in which Kempe changes cannot always free a vertex of degree five](https://hexagonmath.org/2612.02983v1),
version 2, especially Theorem 1.1 and Appendices B and F.
The [supporting repository at v2](https://github.com/righi/kempe-degree-five/tree/v2)
includes an [audit of the twenty-state word and winding argument](https://github.com/righi/kempe-degree-five/blob/v2/notes/oracle_dec14/AUDIT2.md).
That discussion supplies the word model, the use of winding to force a
centre and the short-boundary geometry. Its hypotheses on the cycle
matter. We assume the indicated pattern explicitly, check the required
incidences by binary ranks here and use connectivity to control the
paths after a two-vertex change. No classification from those notes
is assumed. No priority claim is made.
