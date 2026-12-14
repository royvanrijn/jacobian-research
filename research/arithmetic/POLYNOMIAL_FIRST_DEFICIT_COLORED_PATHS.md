# Colored paths at the first deficit for polynomial passports

Consider a minimal polynomial factorization with \(k\ge3\) finite
non-transposition factors of index at least two, containing \(p\)
nontrivial cycles, and \(s=p-k-1\ge1\) individual transpositions.
Use the conventions of [U1–U3](POLYNOMIAL_FIRST_DEFICIT_COMPONENT_REDUCTION.md).
There is one full braid orbit, even one pure braid orbit for each
fixed ordered passport. Thus the admissible geometric factors in U3
give one orbit under its label group.

The key is to bundle **only** the factors having two or more
nontrivial cycles. This leaves an individual transposition available
to separate attachments. Once an unused sheet is available, a
separate rotation on every component removes the ambiguity in
lifting the bundled braids.

## Notation and inputs

Call the bundled factors colors \(A_1,\ldots,A_t\), with \(b\)
nontrivial cycles in total. The unbundled tail consists of the
\(s\) transpositions and \(a=k-t\) individual cycles of lengths
\(c_j\ge3\). Put
\[
 R=A_1\cdots A_t,\qquad r=\sum_j(c_j-1),\qquad
 d=b-1-s-r=t-r .
\]
Indeed \(p=b+a\). Here \(t\ge1\) since \(s\ge1\), and \(b\ge2t\).
There are at least two tail factors. If \(a=0\) then
\(s=b-t-1\ge t-1\ge2\). If \(d>0\) then \(t\ge3\), since for
\(t=1,2\) there is at least one additional cycle and \(r\ge2\).

Use composition right to left and \(Q(A,B)=(B,B^{-1}AB)\).
Work absolutely, with product any full cycle up to simultaneous
relabeling. Fix an order with the colors first and a selected
transposition \(T\) last. A braid carrying any other order to
this one conjugates its pure braid group onto this pure braid
group. We keep all strands marked.

By [H1](POLYNOMIAL_PASSPORT_COMPONENTS.md), removing the tail
from the incidence tree leaves a forest on the sheets and the
\(b\) cycle vertices. Call it the color forest. Its components
are precisely the cycles of \(R\), including fixed points.
Indeed expansion into transposition paths gives a tree on each
component and the product merges its vertices one edge at a time.
Write \(z\) for the number of sheets outside all colors.
A sheet used by \(j\ge2\) colors contributes \(j-1\) to \(e\),
the total number of identifications. Counting components gives
\[
                    b-e+z=1+s+r,\qquad e=d+z.               \tag{1}
\]
A sheet used by just one color will be called free on its cycle.

The external input is the labeled version of Chen, Gendron,
Prado and Tahar, [Theorem 1.7 and Section 8.4](sources/chen-gendron-prado-tahar-isoresidual-curves-2026.pdf),
via [F1–F2](POLYNOMIAL_SINGLE_CYCLE_TAIL_COMPONENTS.md).
The [two-heavy proof, Z1–Z4](POLYNOMIAL_TWO_HEAVY_FIRST_DEFICIT_COMPONENTS.md)
supplies the rotation and capture ideas. Below we give the
argument for multiple colors and additional single cycles.
The low-dimensional finite step concerns words on colored
vertices, independently of the sheets or ramification lengths.

## Lemma C1. Lifting tail arrangements and independent rotations

For a fixed color forest, up to simultaneous relabeling one may
prescribe any minimal tail arrangement on the **labeled** cycles
of \(R\), up to a rotation on each such cycle. If \(z>0\), these
rotations can also be chosen arbitrarily by pure braids.

**Proof.** Bundle the colors into the single strand \(R\).
The labeled roots of F1 are all its cycles, with residues their
positive lengths, and the extra pole has residue \(-N\).
No proper nonempty subsum vanishes. There are \(1+s+r\ge3\)
roots, only simple poles and \(s+a\ge2\) labeled zeros including
one of order one. Neither disconnected case of Theorem 1.7
applies. By F1 deletion of the critical-value collisions preserves
connectedness. The labeled correspondence thus connects the
tail arrangements by pure braids with the \(R\)-cycles marked,
up to simultaneous relabeling. Here \(R\) cannot be the identity
since its index is the sum of the color indices.

Replace the strand \(R\) by the ordered block of colors, with
no internal twist. The result is pure. Crossing a factor \(V\)
left through the block replaces each color by \(V^{-1}A_iV\),
and the inverse move works in reverse. Crossing the block
left through a factor changes that factor by conjugation by
\(R\). Thus the colors undergo a common conjugation transporting
the \(R\)-cycles. After identifying the endpoint with the desired
bundled tuple, the remaining conjugator centralizes \(R\) and
preserves each marked cycle. This leaves exactly the stated
rotation ambiguity.

Suppose \(w\) is outside the colors. For any nontrivial component
\(C\), choose a bundled arrangement with \(T=(w,x)\), \(x\in C\).
All other tails avoid \(w\). Such arrangements exist by attaching
all remaining tails at \(x\), using one fresh component for
each other slot. This uses exactly \(s+r-1\) further components
and gives a tree. Move \(T\) first among the tails by crossings
keeping \(T\) literal. With \(L=|C|\), the \((L+1)\)-st power
of the full twist on the colors and \(T\) conjugates that prefix
by \((RT)^{-(L+1)}\). This is identity on \(C\cup\{w\}\)
and \(R^{-(L+1)}\) elsewhere. It restores \(R,T\).
Undo the gathering, restoring every tail, and use the inverse
\((L+1)\)-st power of the color full twist. The net effect
conjugates the colors by \(R\) on \(C\) alone, leaving the
bundled tuple literal. These full twists are pure.

Transport the loop back by the inverse of the cabled braid
used to reach this arrangement. That inverse acts on the colors
by a common conjugator depending only on the bundled trajectory.
It therefore carries the selected rotation back to the original
marked component. This construction may be repeated at the same
base tuple for every component. It also works when a rotation
acts trivially on the colors. This proves the assertion. \(\square\)

## Lemma C2. Separating and creating identifications

With \(z>0\) one may separate the last color at any shared sheet,
decreasing \(z,e\) by one. With \(z=0\) one may join any isolated
cycle vertex to any specified free sheet on a different color,
increasing \(z,e\) by one. An isolated cycle here is a component
consisting of that vertex and its incident sheets.

**Proof.** The following endpoint control also works at \(z=0\).
Take any chosen component \(C\) of the forest and arrange that
only \(T\) in the tail meets \(C\). In the bundled picture join
\(C\) by \(T\) to the rest and connect the rest as a star using
the remaining factors, as in C1. After lifting, relabel to
restore the colors literally. The placement inside \(C\) may
be unknown. Deleting the last \(T\) gives a prefix with product
\(H\) a full cycle on \(C\) and another on the rest. A full
twist on that prefix followed by relabeling by \(H\) restores
the prefix and conjugates \(T\) by \(H\). Thus its endpoint in
the rest may be prescribed, with the other remaining in \(C\).

Gather \(T\) immediately after the selected color \(B\) by
inverse crossings \((V,T)\mapsto(VTV^{-1},V)\).
The intervening product conjugates the endpoints. Before
gathering, compensate for the intervening tail factors in
the prescribed endpoint. They fix \(C\) pointwise. Later
colors preserve \(C\) setwise and will fix the desired
endpoint in the rest in each application below. Hence the
other endpoint is still in \(C\). Use
\[
 Q^2(B,(u,v))=((u,v)B(u,v),(u,B^{-1}u))
 \qquad(Bu\ne u,\ Bv=v).
\]
Undo the gathering by positive crossings moving the new
transposition right, leaving every crossed factor literal.
The entire operation is pure and only \(B\) changes among
the colors, replacing \(u\) by \(v\).

For separation take \(C=\{w\}\) outside all colors, \(v=w\),
and \(u\) the desired shared sheet. Use its last incident
color as \(B\), so later colors fix \(u\).
For creation take \(C\) the isolated cycle of a different color,
\(u\) the chosen free sheet of \(B\), and \(v\in C\).
The slot hit in an isolated cycle is immaterial up to rotation.
The same construction works for a general \(C\) disjoint from
the support of \(B\) if any slot of \(C\) is acceptable.
\(\square\)

## Lemma C3. Reaching a path

If \(d\le0\), C2 can make every color cycle disjoint from all
others. If \(d>0\), every orbit contains a color forest with
\(z=0\) in which exactly \(d+1\) cycle vertices form a path
with \(d\) distinct shared sheets and all remaining cycles are
isolated.

**Proof.** Separate until either \(e=0\) or \(z=0\), using (1).
Only the case \(e=d>0,z=0\) needs further work. We have
\(3\le t\), \(d\le t\), \(b\ge2t\). Count incidences with shared
sheets. A sheet used \(j\ge2\) times contributes \(j\le2(j-1)\)
incidences, strictly fewer for \(j>2\). Thus there are at most
\(2d\le 2t\) incidences.

If some sheet has at least three colors, there is an isolated
cycle. Suppose it has color \(A\). Some other color has a free
sheet, since otherwise the other colors use at least \(4(t-1)>2t\)
incidences. Join the isolated cycle there by C2. Now \(z=1\),
so separate at the chosen multiply shared sheet. This reduces
the sum of \(\max(0,j-2)\) over sheets by one. Repeat. All
shared sheets now give ordinary edges of a forest on cycle
vertices. Adjacent vertices have different colors.

If there is no isolated vertex, equality in the incidence
bound forces a perfect matching with \(d=t\) and two vertices
of every color. Choose the first color \(B=A_1\) and a free
sheet on one of its cycles. A matched pair containing no
\(B\) exists since \(t\ge3\). Use that pair for \(C\) in the
last clause of C2. If the hit is at its shared sheet, separate
there. The last color is one of the original pair since
\(B\) is first. If the hit is at a free sheet, separate at
the old edge of that pair. In either case the selected
\(B\)-vertex now has degree two and the forest is ordinary
with \(z=0\). There is an isolated vertex by the incidence count.

Take a longest path of length \(l\ge1\). If \(l<d\), an isolated
vertex can be joined to an endpoint of different color.
Indeed the endpoints have degree one and hence free sheets.
An obstruction would force both endpoints and every isolated
vertex to have the same color. Then \(l\ge2\), the other
colors contribute at least \(2(t-1)\) incidences and an internal
vertex of a different color contributes at least one more
than its minimum of one. The two endpoints now give at least
\(2t+1\), impossible. After the join, separate an old edge
off the extended path. This restores \(z=0\) and increases
the maximum path length. A path of length at least two
precludes a perfect matching, so there is still an isolated
vertex if needed. Iteration proves C3. \(\square\)

## Lemma C4. Reordering the path and its attachment slots

For \(3\le t,\ 1\le d\le t\), give each color at least two
distinct letters, one per cycle. The words of \(d+1\) distinct
letters with adjacent colors different are connected by reversal
and the following operation in either direction. Append an
unused letter of a color different from the last, then drop
the first letter. Each path may be normalized with any feasible
oriented distance between its two slots at each internal cycle.

**Proof.** A reversal just reads the path from the other end.
An append is C2, using any free slot at the endpoint. Now
separate at the opposite end. The former endpoint has become
internal if \(d\ge2\), and any distance from one to its length
minus one may be chosen. Every other retained internal distance
is preserved. Appending always precedes dropping, so the dropped
letter cannot be reused in that step.

Reserve two letters of each color. One may shift all the way
into this alphabet. At least \(2t-(d+1)\ge t-1\) reserved letters
are outside the word. If the last letter is reserved, at most
one of them has its color. If the last is unreserved there
are at least \(t\) available, at most two of its color.
Thus \(d+1\) shifts suffice.

For \(3\le t\le5\) the [finite check](verify_polynomial_colored_paths.py)
visits the word graph from one vertex and separately enumerates
all permutations of \(d+1\) distinct reserved letters, testing
adjacent colors. Every valid permutation must be reached, and
the visited size must equal that count. The complete counts
in increasing \(d=1,\ldots,t\) are

| Colors | Sizes |
|---|---|
| 3 | 24, 72, 168 |
| 4 | 48, 240, 1008, 3456 |
| 5 | 80, 560, 3440, 18240, 81120 |

For \(t\ge6\), extend a word to a proper cyclic list of length
\(L=d+2\) using an unused letter avoiding both end colors.
At least \(t-1\ge5\) unused letters represent at least three
colors. All windows of length \(L-1\) on such a list are
connected by shifts. A single-slot replacement by an unused
letter preserving properness gives two lists sharing a window.
It suffices to connect the cyclic lists by such replacements.

Introduce missing colors in duplicate slots until the list
uses \(\min(t,L)\) colors. If \(L\le t\), the colors are now
distinct. Change the set of colors to any prescribed set of
size \(L\) by replacing unwanted ones with missing ones. If
\(L>t\), all colors occur, with one or two doubled colors.
At this stage at least four colors have a spare letter in
either case, since at most two colors are doubled.

Any swap of two different colors with proper end result can
now be performed. Replace the first position temporarily by
an unused letter avoiding its two neighbors and the second
position's color. Move the first letter to the second slot,
then the second letter to the first slot. This uses only
proper lists. In particular singleton colors can be permuted
freely. The two letters of a doubled color may be interchanged
by the same procedure with the temporary color distinct from
their common color. A singleton may switch copies directly.

To change which colors are doubled, replace an occurrence of
an unwanted doubled color by the spare copy of a desired
singleton. First put the singleton away from the neighbors
of that occurrence by permuting singletons. There are at least
four singleton colors when \(L>t\). This permits any choice
of doubled colors.

Finally a doubled color occupies an unordered nonadjacent pair
of positions. With the other pair, if any, held fixed, the
graph of possible positions joined when nonadjacent on the
circle is connected. Indeed it is the complement of the
induced circular adjacency graph on the remaining \(m\ge6\)
positions and has minimum degree at least \(m-3\ge m/2\).
Consequently its edges can be connected by successive edges
sharing a vertex. Each change swaps a doubled occurrence
with a singleton and has proper end result. For two pairs
first move the second pair off the current and desired positions
of the first. At least \(L-4\ge4\) positions remain, containing
two nonadjacent ones. Move the first pair to its target,
then the second. This proves connectivity on the reserved
alphabet and hence on the original one.

To prescribe internal slot distances at a fixed target word,
make \(d+1\) shifts to clear the original path and reverse
these moves. Each inverse appends the dropped letter at the
opposite end, where it is unused. In rebuilding the target,
specify every internal distance as its vertex acquires its
second edge. For \(d=1\) no distances are needed. \(\square\)

## Theorem C5. Complete positive first-deficit classification

For \(k\ge3\) the ordered passport has one pure orbit and the
unordered passport has one full orbit, both absolutely and
literally. The actual group is \(S_N\), with block-count
divisors \(1,N\) and deck one. Put \(v=k+s\). For the \(i\)-th
finite partition let \(m_{ij}\) count parts of size \(j\),
\(h_i=\sum_j m_{ij}\), and let \(n_\mu\) count occurrences
of partition \(\mu\) among the \(v\) factors. The ordered
literal size is
\[
             N^{v-1}\prod_{i=1}^{v}
                 \frac{(h_i-1)!}{\prod_j m_{ij}!}.
\]
Multiply by \(v!/\prod_\mu n_\mu!\) for full size and divide
literal sizes by \(N\) for absolute sizes.

**Proof.** When \(d\le0\), C3 makes the cycles disjoint, so
a labeled \(R\)-cycle is just a color cycle or a singleton.
Any rotations left by C1 commute with every color. When \(d>0\),
C3–C4 give the same chosen path, with its slots, in every orbit.
Letters distinguishing equal cycles are auxiliary and can be
assigned arbitrarily at the start. Append one more unused cycle
at an endpoint of different color with prescribed slot, this
time keeping \(z=1\). Such a choice exists by the endpoint
incidence argument in C3, also for a single edge. The resulting
forest is unique up to relabeling, since its cycle orders and
two-slot distances determine every gluing. Now C1 removes every
remaining phase. Thus two tuples can be brought to the same
color forest and the same tail, up to simultaneous relabeling,
by pure braids.

For fixed product the remaining relabeling is a power of
\(P_N\), realized by full twists, which are pure. The group,
blocks and deck follow from U1. The count is the corrected
[Goulden–Jackson formula in K1](POLYNOMIAL_STABLE_HERMITE_CONNECTIVITY.md),
also [Jones and Zvonkin, Section 1.3](sources/jones-zvonkin-braid-cacti-2002.pdf).
The pure transitivity gives the full assertion by placing the
strands in all orders. \(\square\)

Combining C5 with [Z5](POLYNOMIAL_TWO_HEAVY_FIRST_DEFICIT_COMPONENTS.md)
settles the entire positive first deficit. By U3 the number
of admissible geometric determinant factor orbits is one except
for the repeated-pair case of U2, which has two. The latter
sizes are those of U2 and Z5. This evaluates the label quotient.
It does not assert absolute irreducibility before forgetting
critical-point labels. More general lower-simple and zero-simple
passports remain outside this classification.

Run the C4 finite proof step from the checkout root with
\(\texttt{python3 research/arithmetic/verify_polynomial_colored_paths.py}\).
The internal CPython 3.12.3 run used the standard library only
and returned all twelve counts above. The finite check has no
role in the assertion for \(t\ge6\). The geometric input is
imported. No independent review or formal verification is asserted.

## Corollary C6. Counting the index of the individual cycles

More generally take \(t\ge2\) factors with at least two
nontrivial cycles each, \(b\) such cycles in total, and at least
two additional single-cycle factors, including an individual
transposition. Keep \(s,a,r\) as above, but allow arbitrary
positive \(s\). If
\[
                        s+r\ \ge\ b-t-1,                     \tag{2}
\]
there is one pure and one full component with group \(S_N\)
and the C5 sizes. For example, at the second deficit
\(s=p-k-2\ge1\), one additional individual cycle of length at
least three suffices whenever \(t\ge2\). The unresolved region
with these tail hypotheses requires \(s+r\le b-t-2\).

**Proof.** Equation (1) holds with \(d=b-1-s-r\), now at most
\(t\). C1–C2 require only the tail hypotheses. For \(t\ge3\)
the entire path proof uses just \(b\ge2t\) and \(d\le t\).
If \(d=0\), after separation all cycles are isolated. Join
any two different colors by C2 to make \(z=1\). If \(d<0\),
there is already an outside sheet after separation.

For \(t=2\) and \(d>0\), either \(d=1\) or \(d=2\).
In the latter case \(b\ge5\) since \(s+r\ge2\).
All shared sheets at \(z=0\) are ordinary. Two separate
edges can be made into a path by attaching an isolated
vertex at a differently colored end and removing the other
edge. Single edges can change either letter by appending
at the other end and dropping the old one. For a path
\(A_i B_j A_h\), two shifts give
\(A_h B_l A_m\) with arbitrary \(l\ne j,\ m\ne h\).
Taking \(m=i\) permits any change of the middle vertex,
up to reversal. Thus either endpoint can also be replaced
while restoring the desired middle. Every path with the
opposite central color joins this family by a shift.
Distances can be prescribed in the same moves. Another
append is always possible since each color occurs at least
twice among all vertices. This proves transitivity in C5
also in these cases.

For the group, in each case choose the representative with
\(z\ge1\). Now \(R\) has a part of size one. F3 applied to
the bundled tuple gives \(S_N\), since a tail is a
transposition and the parts have gcd one. This subgroup
already belongs to the original group. The size calculation
in C5 applies. Finally \(p-k=b-t\), so at the second deficit
\(r\ge2\) more than supplies (2). \(\square\)
