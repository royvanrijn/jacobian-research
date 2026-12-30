# Parity within a class after two adjacent deletions

Use the [two adjacent deletions](KEMPE_ADJACENT.md#two-overlapping-deletions)
in a simple sphere triangulation of minimum degree five with all
triangles facial. The endpoints have degrees five and either five
or six. Their deletion leaves a disk \(D\) with rim length six or
seven. We study a single bad class, meaning a whole Kempe class
in which the two omitted vertices can never be given distinct
available colours. [Examples exist](KEMPE_CHOICE.md) even with
the short separators excluded.

For a fixed named rim word \(w\) let \(F(w)\) count its extensions
in the class. We normalize by order of first appearance and count
the class modulo palette permutation. Each surviving word uses at
least three colours and hence fixes the names uniquely. A transfer
means that some colour is available at both omitted vertices.

**Theorem (Signed counts and the heptagon bound).**
In either length every \(F(w)\) is even. At length six it is even
separately at each value of the bit defined below. At length seven
the counts at \(0101023,0102012,0102021\) are even separately at
each bit and \(4\mid F(0101023)\). A bad class at length seven
containing a transfer has at least **104** members up to permutation.

## One bit of a disk colouring

Write \(n=|V(D)|\) and \(d_a\) for the sum of degrees in \(D\) of
the vertices coloured \(a\). Track the bit
\[
                        s=n+d_0\pmod2 .
\]
Use the four binary pairs as colours with addition by xor. For
\(h=1,2,3\) consider the two palettes \(\{0,h\}\) and its complement.
Let \(c_h(w)\) be the number of rim edges between palettes and put
\[
   p(w,h)=|w|+c_h(w)/2\bmod 2,\qquad p(w,0)=0.
\]
Then \(d_0+d_h\equiv p(w,h)\) for \(h\ne0\). Indeed the degree sum
counts edges between palettes modulo two. Each triangle has two such
edges, so their number is the number of triangles plus \(c_h/2\).
The number of triangles is \(2n-2-|w|\).

For direction \(h\) let \(t_h\) count the components on \(\{0,h\}\)
meeting the rim, and \(m_h\) the components of **either** palette
missing the rim. A disk version of the
[component parity argument](PAIRING_SWITCHES.md#the-parity-of-the-number-of-components)
gives
\[
                 s\equiv\sum_h(t_h+m_h)\pmod2 .                 \tag{1}
\]
Indeed draw just the induced graph on \(\{0,h\}\) in the plane,
with \(v_h\) vertices, \(e_h\) edges and \(k_h\) components.
Its bounded complementary regions correspond to the components
of the other palette missing the rim. Within each triangle off
the first graph, normalizing the barycentric coordinates on
the other palette retracts to its induced subgraph. These maps
agree on common edges, and on a rim edge the retraction stays
on the rim. The exterior joins precisely the components meeting
the rim. Euler thus gives \(t_h+m_h=k_h+(e_h-v_h+k_h)\).
Sum modulo two, using \(\sum v_h=n+2|\{x:x\text{ has colour }0\}|\)
and \(\sum e_h=d_0\).

Switching a component missing the rim preserves \(s\). If the
switch uses 0, compare with an untouched colour via \(p\).
Consequently within a fixed \(w,s\) the total number of incidences
with interior components is even. Each marked component switches
to the reverse incidence, without changing its vertex set.

## Transport between words

Use the [interval translations](KEMPE_ADJACENT.md#equations-within-one-exterior-class)
on the noncrossing path pairing \(P\) of the changes of the held
bit in direction \(h\). The contacts of a palette belong to the
same component exactly when they lie on the same side of each
path. This is the [region rule](KEMPE_FIVE.md#what-information-crosses-a-ring).
In particular \(t_h\) is the number of distinct interval membership
vectors on the positions coloured 0 or \(h\).

Suppose such translations send \(w\) to \(v\) before renaming.
First do the switches in the palette outside \(\{0,h\}\), giving
an intermediate word \(x\) that uses the new letters there and
the old ones elsewhere. These switches leave \(d_0\) unchanged.
The rest leave \(d_j\) unchanged for a fixed \(j\notin\{0,h\}\).
In the normalized output the class named 0 was named \(v_0\).
Thus the change of \(s\) is
\[
                p(x,j)+p(v,j)+p(v,v_0)\pmod2 .                 \tag{2}
\]
The pairing and \(m_h\) persist, with the direction renamed too.

Split \(F(w)\) into \(F(w,s)\). Tag an interval orbit by its actual
pairing and the list of normalized indices \((w,h,s)\) it reaches.
For each tag \(T\) use the same count \(z_T\) at each index.
The equality follows by a fixed interval translation and renaming,
invertible on extensions with the specified pairing. The
[checker](replay/check_kempe_signed.py) verifies that repeated
normalized word-direction indices have consistent changes (2)
and that every index regenerates exactly the same tagged orbit.
This is the interval counting argument of
[Dvořák and Lidický, Observation 4 and Theorem 5](https://arxiv.org/pdf/1907.04066#page=5)
with an extra degree parity and the restriction to one class.

For each \(w,s\) impose the three count equations and the sum of
(1) over that part of the class. The interior incidences cancel.
Over \(\mathbb F_2\) the rows are
\[
 F(w,s)=\sum_{T\ni(w,h,s)}z_T,\qquad
 sF(w,s)=\sum_{h=1}^3\sum_{T\ni(w,h,s)}t_h(w,T)z_T .            \tag{3}
\]
Generate the [surviving words](KEMPE_ADJACENT.md#equations-within-one-exterior-class)
first. Pair the first transition to each possible partner recursively
on the two sides. Generate every subset of intervals for each
pairing, discarding the pairing if any output word is absent.

| Length | Words | Rows | Variables | Binary rank |
|---|---:|---:|---:|---:|
| 6 | 16 | 128 | 90 | 90 |
| 7 | 65 | 520 | 410 | 408 |

The checker reduces each claimed zero coordinate or sum of two
coordinates against these pivot rows. This proves the evenness
claims. For the factor four follow the five words cyclically
\[
 0101023,\ 0101203,\ 0101213,\ 0101231,\ 0101232
\]
using directions \(2,1,2,3,2\). For every surviving pairing the next
word occurs, with the same target direction for all source pairings
on that step. Formula (2) changes the bit on just the first step.
The maps for distinct source pairings have disjoint images since
the target direction recovers the pairing. Thus going around once
injects each bit part into the other. They have equal sizes, both
even at the first word.

## The remaining small sizes

For length seven put \((a,b,c,d,z,f)\) equal to the counts of
\[
 0101023,\ 0102012,\ 0102013,\ 0102021,\ 0102121,\ 0121023
\]
respectively. Let \(X=c+f\). The [rational projection](KEMPE_ADJACENT.md#a-pentagon-next-to-a-hexagon)
has dimension six. Checking on a basis shows that these coordinates
determine the whole vector and
\[
 \begin{split}
 N=\sum_w F(w)&=16(b+d)+20(X+d-b)-5a,\\
 F(0102101)&=b-z,\qquad F(0123121)=X-a,\\
 F(0102103)&=c+d-b,\qquad F(0121203)=f+d-b .
 \end{split}
\]
There are \(6(b+d)\) transfers. Since \(a\le X\) and
\(X\ge2(b-d)\), we have \(N\ge16(b+d)+5X\).
Thus \(N<104\) with a transfer gives \(2\le b+d\le6\) and
\(X\le14\). Enumerate nonnegative even coordinates in these bounds
with \(4\mid a,\ z\le b,\ a\le X\), reconstruct the counts and
reject a negative entry or \(N\ge104\). Just five candidates remain.

| \((a,b,c,d,z,f)\) | \(N\) | Obstruction |
|---|---:|---|
| \((0,2,0,2,0,0)\), \((0,2,0,2,2,0)\) | 64 | Empty set at a word of count two |
| \((0,0,0,2,0,0)\) | 72 | Ten incidences at 0123102 |
| \((0,2,2,0,0,2)\) | 72 | Ten incidences at 0123012 |
| \((0,2,2,0,2,2)\) | 72 | Ten incidences at 0123121 |

Here is the test in **small**. At a named word of count two each
extension has at most one interior component over all six pairs.
Distinct switches have distinct outputs since the changed vertices
and their old and new colours recover the move. Enumerate triples
of pairings with every output of positive count. With each triple
try either no interior component or one in any direction. This
determines \(s\) by (1).

For every interval output of count two require a surviving choice
at that word with the same pairing in the transported direction,
the same presence or absence of an interior component in that
direction, and the prescribed bit from (2). Delete failing choices
until stable. No choice from an actual extension is ever deleted.
This gives the first row of the table.

In each remaining row the target word has count four. For each
source word of count two, if all remaining choices force an
interior component in the same direction with the same pairing,
transport both extensions to every target index reached in that
direction. This gives two distinct extensions per target direction
and pairing. Count each such combination only once. Different
pairings in a direction give disjoint images. Different directions
mark different components even at the same extension. The checker
finds at least five combinations at the indicated target, giving
at least ten interior incidences there.

But on four extensions the simple graph of interior switches is
[triangle-free](KEMPE_ADJACENT.md#adjacent-pentagons).
That argument uses only a fixed naming and a triangle through each
interior vertex, so applies to the heptagon as well. There are at
most four edges and hence at most eight incidences. This excludes
the three remaining rows and proves the theorem. \(\square\)

## Replay and scope

Run with CPython 3.12.3 and the standard library from the repository root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_signed.py
~~~

The calculation concerns all orders at the two specified boundary
lengths. It proves necessary restrictions within a bad class.
The [choice problem](KEMPE_CHOICE.md#what-remains-possible) is
open. No upper bound on the size of such classes is used or proved.
