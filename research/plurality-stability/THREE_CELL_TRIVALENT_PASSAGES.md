# Routing through arbitrary Gaussian three-cell passages

Let \(A\) be a balanced planar Gaussian noise-stability maximizer,
\(0<r<1\), \(h=\sqrt{1-r^2}\le .008\). Assume
\[
 S'_r(A)\le S'_r(T),\qquad W_A\le W_T,\qquad
 p\text{ an adjusted triple tie},\quad |p|\le .00002 .
\]
Here \(T\) is the simplex, the derivative holds the partition fixed
and \(W_A=2N_A(\arccos r)-N_A(2\arccos r)\) with
\(N_A(t)=1-S_{\cos t}(A)\). The comparisons hold at the
[minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests).
The tie is a trivalent junction by [RT1](THREE_CELL_RECEIVER_TRANSFER.md).
Cut the jump graph transversely at a generic radius in \((21.1,22)\)
about zero. A tag is the unordered pair of labels on a jump arc.

**TVP1.** Suppose no simple cycle of the cut graph passes through
\(p\). Then \(A\) is the simplex up to the usual symmetries and
null sets. There is no restriction on the passages along the three
branches, including their numbers of vertices, lengths and spacing.

In fact it suffices to impose the cycle condition **after separating
each four-valent contact along its two constant tags**. This last
qualification matters when apparent connections use a switch at a
tangency. We first prove the result for trivalent networks, then
justify separation. Only the finite cut graph is used.

The key is to follow directed edges of the original tag between
closed boundaries of the third label. This keeps both alternatives
at a split within the same two tags for as long as needed. The
positive quadratic form on their union pays for passage even when
both alternatives change tags. The six-vertex calculation below
illustrates the need for that step.

## Six vertices with labels

Use a piece of the [RA3 bridge tree](THREE_CELL_REJOINING_ARMS.md#reading-the-test-from-the-graph-ra3)
with two bridges at distinct attachments \(0,1\), both tagged \(ij\).
All six vertices are trivalent. Close the bridge stubs along the
exterior by an auxiliary \(ij\) edge as in [NP1](THREE_CELL_NESTED_PASSAGES.md#enumeration-with-labels).
The three tags form perfect matchings. Number the other vertices
so \(ij=01|23|45\). Up to interchanging the attachments, relabeling
the two internal pairs and their ends, exchanging \(i,j\) and
reflecting the drawing, the list is as follows. The count is of
ordered matching pairs with the given fixed \(ij\) before quotienting.

| \(ik\) | \(jk\) | Count | Boundary through 0, with return to 0 implicit | Route lengths in edges |
| --- | --- | ---: | --- | --- |
| 01,23,45 | 02,14,35 | 16 | 014532 | 1 and 5 |
| 01,24,35 | 02,13,45 | 16 | 013542 | 1 and 5 |
| 01,24,35 | 02,14,35 | 16 | 0142 | 1 and 3 |
| 02,13,45 | 04,15,23 | 8 | 023154 | 3 and 3 |

The third row also has a \(35\) digon of the two indicated tags.
The last row has no constant-tag side on the indicated boundary.

For completeness the [checker](check_three_cell_trivalent_passages.py)
tries \(15^2\) matching pairs. After deleting the closing edge, the
piece must stay connected on deleting any one more edge. For each
survivor try the two cyclic orders at each vertex. Traverse a dart
to its other end and turn to its cyclic successor there. Require
five faces by Euler's formula for six vertices and nine edges,
and one label around each face, determined at each corner by
the common label of its incident tags. This is sufficient for a
labeled sphere drawing by thickening the rotation system and
capping its boundary walks. Use a face at the closing edge for
the exterior. The two choices of exterior side of the closing
edge correspond to the same open passage in a disk with the
stubs exposed. Each of the 56 pairs has two reflected rotations.
This enumerates combinatorial possibilities only.

## Paying both ends when both routes change tags (TVP2)

In [NP3](THREE_CELL_NESTED_PASSAGES.md#path-comparison-and-corrected-normalization-np3)
drop the constant-route condition for a pair of combined physical
length at least \(5h\) using at most two tags **in union**. Keep
the other hypotheses and the .04 reserve. Work in units
\(b=h/\sqrt r\), suppress the common factor \(b\), put
\(\kappa=.085\), \(w(x)=e^{-|x|^2/(2(1+r))}\), and use
\(\phi,\Phi,Q_0=1-\Phi\) for the standard normal density, cdf
and tail. Recall
\[
 P=\int_0^\infty t e^{\kappa t}\phi(t)\,dt,\quad
 R(x)=\int_x^\infty(t-x)e^{\kappa t}\phi(t)\,dt,\quad
 X(u)=\int_0^{u/2} e^{-2\kappa t}
  [\Phi(t)+\Phi(u-t)-1-\kappa^2/2]\,dt .
\]
NP3 (4) already handles total length through 9. For longer
untruncated pairs let \(x\le y\) be the lengths. Choose the shorter
with probability .6 and the longer with probability .4, independently
conditional on arrival. By [BA (3)](THREE_CELL_BRANCHING_ARMS.md#a-surface-surplus-independent-of-later-switches)
on the **whole union**, the actual square after the reserve pays
coefficient 1.2 against the untagged kernel on both squares and
both cross products. None of these pairs has a short patch point.
This is one quadratic form comparison before restricting the
resulting positive scalar kernel to subsets.

The target on the two individual squares costs coefficients 1.2
and .8 by the chord bound. The remaining .4 on the longer supplies
at either end at least \(.4X(y)\) times its squared weight, by the
half-interval estimate in NP3. The charge at that end in the same
units is at most
\[
                3.04P-1.008R(x) .                            \tag{1}
\]
Indeed use NP3 (3) with \(p_i=.6,.4\), dropping the favorable
\(R(y)\) term. These probabilities also meet the different-arm
bounds there.

For the cross products take distances \(s,t\) from that end on the
shorter and longer routes. Use \(s+t\le a=9/4,\ s\le x\). The two
end regions are disjoint up to measure zero in the **longer**
coordinate since \(y\ge 2a\). Even a very short route can therefore
be used in full from both ends. The chord is at most \(s+t\) and
the weight product relative to the endpoint square is at least
\(e^{-\kappa(s+t)}\). Both orders supply at least \(2.4C(x)\), where
\[
 C(x)=\int_0^a \min(x,t)e^{-\kappa t}\phi(t)\,dt .
\]
Put \(v=\min(x,4.5)\). Then \(y\ge9-v\), \(C(x)=C(v)\)
and \(X\) is increasing above 4.5 by the positive integrand and
monotonicity in its length parameter. For \(x\le4.5\) use
\(R(x)\ge\phi(x)-xQ_0(x)\). For \(x>4.5\) drop \(R\) entirely.
The directed bounds are
\[
 .4X(9-v)+2.4C(v)+1.008[\phi(v)-vQ_0(v)]-3.04P>.049,
                   \qquad 0\le v\le4.5 .                    \tag{2}
\]
At \(v=4.5\) the bracket with its multiplier is below .001,
so (1) is covered in both cases.

Use the NP3 stops at physical lengths 20, 20.5 and 21. If just
the longer route truncates, it retains more than \(50b\). At the
start its .4 surplus pays both costs by \(.4X(50)>3.04P\).
At its truncated end the other half pays its own cost. For the
shorter route's exit use the unselected last \(5b\) of the full
longer route as in NP3, with \(1.2X_{.089}(5)>1.92P\). If both
truncate choose fairly and use the separate terminal bounds of
NP3. These payments use disjoint pairs, with the same conditional
expectation argument as NP3. This proves TVP2.

## Routing an arbitrary trivalent passage (TVP3)

Consider the component of \(p\) in the cut graph with interior
degrees three. Suppress ordinary points. If \(p\) lies on no
cycle, all three incident edges are bridges. Apply RA3 up to
the first further branching on each arm. Every exterior subtree
beyond a bridge reaches the circle by parity for an incident
label. At a branching piece use the two terminal continuations
of NP3. It remains to cross a connected passage with two bridge
stubs. By RA3 these have the same ordered sides in the direction
of travel, say \(i\) left and \(j\) right.

The facial cycle construction is related to the two-factors of
plane bipartite cubic graphs discussed by H. Fleischner,
*On regulating sets and the disparity of planar cubic graphs*
(1974, introduction). Here we need directed access between two
prescribed stubs and freedom to take either side of a visited
cycle. We give the argument in full.

1. **Separate the third label.** Every vertex of the passage
   has exactly one edge of each of \(ik,jk,ij\), counting the
   stubs. The first two tags therefore partition the vertices
   into disjoint simple alternating cycles, allowing digons.
   At every vertex of a cycle the sector between the two
   cycle edges away from the \(ij\) germ has label \(k\).
   The trace of \(k\) stays on one side all around the cycle.
   If this were the unbounded side, all other germs would
   leave into the bounded side and the connected component
   could never reach the cut. Thus \(k\) is the interior
   trace. The interiors are disjoint, since no other cycle
   of this component could lie within one and connect to it.
   Other components inside are allowed.
2. **Direct the remaining edges.** Orient every \(ij\) edge
   with \(i\) on the left. Contract each alternating cycle.
   The \(ij\) germs alternate incoming and outgoing around
   the cycle, since the two exterior labels in cyclic order
   exchange places at each successive vertex. Thus every
   contracted vertex is balanced, with loops counted in both
   degrees. The entry stub points in and the exit stub out.
   A directed path joins them. Otherwise the set reachable
   from the entry has a net inflow, contradicting balance.
   Erase repeats in the contracted graph.
3. **Lift the path.** At each visited cycle the entering and
   leaving edges have distinct endpoints, since there is just
   one \(ij\) germ per vertex. Either intervening arc can be
   used. All choices give simple paths since no cycle is
   revisited. Mark all the directed \(ij\) stretches, including
   ones internal to the passage. Their ordered sides are the
   original ones. Distinct visits have disjoint edges, and
   the bridge tree separates the initial branches. The unused
   edges of the graph need no choice.

All short boundaries on an arm now have the same interior
trace \(k\), and no ordinary stretch has tag involving \(k\).
By [NP2](THREE_CELL_NESTED_PASSAGES.md#a-stronger-forbidden-interval-from-the-exterior-np2)
each boundary has physical perimeter below \(2.30h\) or
above \(5h\). For the former take the shorter arc. The
[collective flux LCH2](THREE_CELL_LENS_CHAINS.md#collective-flux-and-weighted-area-lch2)
and the short comparison NP3 (5)–(6) apply to the entire family
on that arm. For the latter use TVP2. Each visited cycle is
treated as a separate passage in the stopping rule. This is
legitimate even if the selected path stops within the original
bridge piece. At first branching each terminal continuation
keeps one of its adjacent labels and hence has at most two
tags. These choices give exactly the expected payment for
[LP recovery](THREE_CELL_LENS_PERIMETER.md#the-surface-amount-needed-for-rigidity).
This proves TVP1 for trivalent networks.

## Contacts and the remaining obstruction

At every four-valent vertex [G20 and its cusp description](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
give two tangent graphs. Pair the opposite continuations of
each fixed tag, retaining its ordered sides. In disjoint small
disks separate the graphs by widening the middle strip. This
gives a plane drawing with unchanged traces on the untouched
edges and no new crossing. For example in local graph coordinates
push the upper and lower graphs apart by opposite smooth bumps,
positive at their center, with width \(\epsilon\) and height
\(\epsilon^2\). The modified portions have length \(O(\epsilon)\).
Use the same abstract graph for all sufficiently small widths,
suppressing the new ordinary points. No artificial curve is used
as an interface in a stability test.

Apply TVP3 in this drawing, **measuring all lengths on the
original arcs**. The combinatorial paths and cycles have
continuous unit-speed realizations there and are injective
apart from finitely many contacts. A repeated point carries
no arclength. There are two issues with transferring the proof.

* **Bounded sides.** For a drawn cycle let \(D\) consist off
  its original trace of the points eventually inside. Membership
  stabilizes by winding number, since the drawn curves converge
  uniformly. These sets have disjoint interiors up to null sets
  for distinct routed cycles. Along every open arc the side is
  unchanged away from contact points. The indicators converge
  in area by dominated convergence. The divergence identity
  for any smooth field on the cut disk passes to the limit,
  since the changed lengths tend to zero. Thus the perimeter
  measure is ordinary length on the open arcs with the indicated
  normal, with no atom at a contact. The Euclidean and weighted
  area upper bounds of [MP1](THREE_CELL_MIXED_PASSAGES.md#a-forbidden-range-for-closed-boundaries-mp1)
  and LCH2 also pass to the limit on the drawn Jordan domains
  (use the actual varying perimeters in those inequalities).
  In particular MP (1) holds by integrating the smooth field
  \(\nabla U_k\) and using the actual gradients on the limiting
  arcs. Periodic chord and centroid estimates only require the
  continuous closed arclength parametrization. The exterior
  sets obtained by deleting these bounded sides from \(A_k\)
  have no reduced boundary of positive length on a deleted
  arc, by the other trace there. All amplitude, perimeter and
  patch estimates of NP2–NP3 therefore apply directly to the
  original arcs. No winner or stability assumption has been
  made on the modified drawing.
* **Recovery of the three faces.** The surface allocation and
  unit-speed bounds in [RA1](THREE_CELL_REJOINING_ARMS.md#allocating-the-actual-interaction)
  use edge multiplicity one almost everywhere, which still
  holds. For the face comparison in [FR (3)–(5)](THREE_CELL_FINITE_ARM_RIGIDITY.md#the-charge-for-replacing-the-inside-of-a-disk)
  take a generic stopping radius avoiding the finite set of
  contact radii and use the first hits. For small enough bumps
  the circles and their crossings are unchanged, including
  which hit is first. The stopped drawn triple is embedded.
  Give its three faces the germ labels. On every smaller
  generic circle their assignment stabilizes as the bumps
  shrink. Indeed the crossing list and oriented sides there
  eventually agree with the original paths, and at least one
  crossing occurs. These labels give the comparison assignment
  almost everywhere by polar integration. In particular at
  marked crossings the actual sides agree, and the signed
  crossing identity used in FR holds circle by circle. The
  same argument gives the constant labels on gaps between the
  strips, by connecting any two gap points away from the paths
  in such a gap before shrinking the bumps. For a specified
  stopping radius take generic radii tending to it from below.
  First-hit parameters increase to the first-hit parameter
  by continuity and compactness. Below the limiting circle
  the crossing lists of the stopped paths stabilize at almost
  every radius. Thus the same assertions hold there as well.
  The charges for unmarked crossings, later returns and small
  components are those of RA1 on the actual graph. The selected
  triple remains connected there. All integrals and estimates
  in LP recovery are unchanged.

This proves TVP1 with mixed valences. A cycle through \(p\)
in the separated graph also forces one in the original graph,
by erasing repetitions away from \(p\) in its closed trail.

**What a counterexample must contain.** With the stated central
tie and comparisons there must be a closed boundary through \(p\)
of one of the three incident labels, with that label on the
bounded side, after separation. Indeed any simple cycle through
\(p\) traps at least one sector there. Follow its face in the
separated component. This bounded face cannot reach a cut leaf,
and its boundary walk in that component is simple. A repeat at
a trivalent vertex would use two sectors with the same label.
Equivalently, for each label follow its two incident edges at
\(p\), always retaining that label. If each such trace reaches
the cut then rigidity follows. Other components are immaterial.

The trapped boundary alternates the two tags containing its
label. It has another trivalent vertex, since the two tags at
\(p\) differ. By [UC1](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md)
that vertex lies outside radius \(.1-5.2h/r\). The two paths
to it give physical perimeter greater than
\(2(.1-5.2h/r-.00002)>14h\). In particular the remaining
cycle cannot be treated as a short face. This argument neither
forces the central tie nor excludes such a cycle. The unrestricted
correlation interval is unchanged.

## Replay

Run [check_three_cell_trivalent_passages.py](check_three_cell_trivalent_passages.py)
with the repository Python environment and assertions enabled.
It imports the Arb functions and lower sum for \(X\) from
[the NP checker](check_three_cell_nested_passages.py). It uses
90 intervals of width .05 in (2), taking \(C\) at the left
endpoint and the decreasing terms at the right. To integrate
\(C\), put \(t=\min(v,a)\), \(E=e^{\kappa^2/2}\). Its value is
\[
 \phi(0)-e^{-\kappa t}\phi(t)
 -\kappa E[Q_0(\kappa)-Q_0(\kappa+t)]
 +t E[Q_0(\kappa+t)-Q_0(\kappa+a)] .
\]
The computation verifies the finite enumeration and scalar
inequalities. The routing, separation and recovery arguments
are analytic.
