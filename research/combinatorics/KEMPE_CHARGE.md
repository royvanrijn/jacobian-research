# Comparing contractions across an edge between high vertices

The [failure of prescribed transfers](KEMPE_CHOICE.md) suggests
using all contraction witnesses. Here one discharging rule puts
every positive contribution behind a ring of length at most eleven.
At one kind of edge the two endpoint calculations give incompatible
strict inequalities, even though neither calculation by itself
excludes the endpoint. Positive contributions elsewhere remain
an open problem.

## The charge and the comparison

Work under the hypotheses of a least counterexample completed to
a simple sphere triangulation \(G\). Use only the
[low degree and short separator reductions](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
and colourability of smaller planar graphs. In particular every
edge has positive weight
\[
                        S_{xy}=\chi_{G/xy}(4)/24 .
\]
This counts colourings up to permutation with just \(xy\)
improper. It is also the [rank-four incidence](PAIRING_PLANAR.md#vertex-cuts-in-the-row-space)
at the singleton cuts of its two endpoints. Indeed a triangular
face misses both. The degrees sum to at most \(n+2\) by the
two common neighbours, so the endpoints cover at most \(n\)
of \(2n-4\) faces. The Euler degree bound gives \(n\ge12\).

Let \(H\) be the subgraph induced by the **high** vertices, those
of degree at least seven. At each vertex \(x\) write \(d=d(x)\),
\(q=|N(x)\cap H|\) and \(k\) for the number of degree-five
neighbours. Use the charge
\[
 C(x)=
 \begin{cases}
 2-q & d=5,\\
 0 & d=6,\\
 k-2(d-6) & d\ge7.
 \end{cases}
\]
Its sum is 24. Euler gives this for \(2(6-d)\), and each edge
from a five to a high vertex moves one unit to the high end.

**Theorem (Positive charge and the two ends of an edge).**
Every vertex of positive charge sees a high vertex.

* A positive five has \(q=1\) and at least two neighbours of
  degree six. If it sees two fives they are consecutive on its
  link.
* A positive high vertex has degree at most nine and charge at
  most three. If \(q=1\) it has degree seven and charge one.
  Up to rotation and reflection its link degrees, with \(Y\)
  denoting the high neighbour \(y\), are
  \[
               555666Y \qquad\text{or}\qquad 655566Y .
  \]

For either of these last two orders let \(a,b\) be the neighbours
immediately before and after \(Y\). Write \(s=S_{xu}\) at the
first five \(u\) in the displayed order. Then
\[
 \Delta(x,y)=S_{ya}+S_{yb}-S_{xa}-S_{xb}
     =
 \begin{cases}
   (S_{xy}+2s)/2 & 555666Y,\\
   (S_{xb}+13s)/18 & 655566Y .
 \end{cases}                                                     \tag{1}
\]
In particular \(\Delta(x,y)>0\). Since \(a,b\) are the same two
face tips from either end, \(\Delta(y,x)=-\Delta(x,y)\).
An isolated edge of \(H\) cannot have both ends positive.

Here is a global consequence. Write \(P\) for the number of fives
with just one high neighbour, \(L\) for the number of degree-one
vertices of \(H\), and \(I\) for its number of isolated edges.
Discarding negative charges gives
\[
 24 \le P+L-I+
 \sum_{x\in H,\ q(x)\ge2}
           \max\{0,\min(3,12-d(x)-q(x))\}.                     \tag{2}
\]
Indeed \(k\le d-q\) and no five has charge two. In particular
if \(H\) is a matching with isolated vertices allowed, then
\(P+|E(H)|\ge24\). For independent high vertices at least 24
fives must each have just one high neighbour.

## A uniform boundary computation

**Proof of the theorem.**
At a positive centre delete it and all its neighbours of degree
five or six. Keep the high neighbours. If the centre is high then
\(k>2(d-6)\), so \(d\le11\). The link is induced since all triangles
are facial. Each deleted neighbour of degree \(j\) contributes an
outer path of \(j-4\) edges, between the two outer tips of its link
edges in the original ring. The outer paths meet only at the
prescribed consecutive tips. A vertex outside the closed star seeing
nonconsecutive neighbours would give a separating quadrilateral
with the centre. Two consecutive neighbours have only the one
outer common neighbour, by faciality of triangles. This is the
[second ring argument](KEMPE_FIVE.md#the-degrees-of-the-five-neighbours)
at arbitrary centre degree.

Join each run of paths to its bounding high neighbours, retaining
edges between consecutive high neighbours. The result is a simple
rim. Let \(j_6\) count the sixes on the link and \(r\) count the
runs of deleted neighbours following a high neighbour, zero for
a wholly deleted link. The rim length is
\[
                \ell=d+j_6+r\le 2d-k .
\]
Indeed the retained vertices give \(q\) positions and the paths
give \(k+2j_6+r\). We have \(r\le q\). Thus \(\ell\le11\) at
a positive high vertex and \(\ell\le10\) at a positive five.
Chords on the exterior side are allowed.

In [the checker](replay/check_kempe_charge.py), generate the cyclic
degree words over \(5,6,Y\) for these centre degrees and retain
positive charge only. Use the least rotation or reflection and
then, if present, put a high vertex last. The interior graph is
constructed from the paths above. The exterior need never be
enumerated. The following three tests are necessary under minimality.

1. Begin with all proper four-colour words on the rim, identifying
   palette permutations. Discard those permitting an interior
   filling. In each of the three binary directions generate all
   noncrossing pairings of the rim transitions. For each pairing
   translate every subset of its intervals and normalize the
   results. Discard a word if in some direction every pairing
   gives a discarded output among these subsets. Repeat to stability.
   By the [interval lemma](KEMPE_RINGS.md#the-boundary-operation)
   no actual exterior word can be lost. There must be a survivor
   by colourability of the smaller exterior.
2. For every spoke there must be a survivor admitting an interior
   assignment with just that spoke improper, because \(S>0\).
   The witness may depend on the spoke.
3. For a wholly deleted link, cone the exterior rim with a single
   new vertex. The resulting planar graph is smaller, so some
   survivor uses at most three colours.

Here are the numbers of cyclic degree words retained. All figures
count degree words, even when the tests examine many rim colourings
per word. Only the two symbols 5 and 6 specify degrees exactly.

| Rim length | Positive | After 1 | After 2 | After 3 |
|---:|---:|---:|---:|---:|
| 5 | 1 | 0 | 0 | 0 |
| 6 | 2 | 0 | 0 | 0 |
| 7 | 5 | 0 | 0 | 0 |
| 8 | 12 | 3 | 3 | 3 |
| 9 | 25 | 9 | 8 | 8 |
| 10 | 55 | 24 | 19 | 18 |
| 11 | 70 | 32 | 25 | 25 |

The checker stores one bit per degree word of the given length.
For a source rim colouring and direction it intersects masks
over each pairing's outputs, then takes the union over pairings.
Each deletion is permanent and the process terminates. The interior
search assigns all four possibilities at each new vertex, testing
edges as soon as both colours are known. With one prescribed error
it prunes only a second error or an error off the tested spokes.
Direct inspection of all surviving degree words by the checker
gives the degree and charge restrictions of the theorem.

## Why the comparison is strict

For the two remaining links of a high vertex with \(q=1\),
use the [orbit count equations](KEMPE_ADJACENT.md#equations-within-one-exterior-class)
on all exterior colourings. Both rims have length eleven. All
surviving words use at least three colours. For each word \(w\)
let \(F(w)\) count its extensions for a fixed naming. In each
direction this equals the sum of the variables for the surviving
interval supports containing that index. Eliminate the support
variables first over the rationals.

| Link | Surviving rim words | Rows | Variables | Rank | Dimension on \(F\) |
|---|---:|---:|---:|---:|---:|
| 555666Y | 3,592 | 10,776 | 8,461 | 7,159 | 2 |
| 655566Y | 3,546 | 10,638 | 8,382 | 7,076 | 2 |

For each edge \(e\) used in (1), at least one endpoint is deleted.
Let \(B_e(w)\) count interior assignments with just \(e\)
improper. Thus
\[
                        S_e=\sum_w B_e(w)F(w).
\]
There is no stabilizer factor since every surviving word fixes the
names. Exterior chords impose no extra test on the interior filling.
The checker counts all assignments with exactly one violation and
checks the corresponding identity in (1) on both basis vectors.
This proves (1) without requiring nonnegativity in the elimination.
Positivity enters when applying it to actual contractions.
\(\square\)

## Scope and next obstruction

Run with CPython 3.12.3 and the standard library from the root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_charge.py
~~~

This is a finite calculation on cyclic words generated by one
charge inequality. It reads no list of configurations. It leaves 54
degree words after the three tests. Survival is a necessary condition
and gives no example of an uncolourable graph.

The open issue in (2) is to bound the remaining positive terms
together. For example, on a component of \(H\) with several edges,
one can compare (1) at its leaves with the contractions imposed
at their neighbours. A separate problem persists even for independent
high vertices, where all positive charge comes from fives with a
unique high neighbour. A further argument must use the same
\(S_e\) at every occurrence of an edge. Assigning weights afresh
at each centre cannot give the contradiction across (1).
