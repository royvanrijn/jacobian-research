# Complete D900 comparison through .898

The independently aligned-arc gain relative to the simplex is
strictly negative for every nonconstant balanced width profile
throughout
\[
 [r_0,r_1]=[1793/2000,449/500]=[.8965,.898].
 \tag{B3}
\]
This continues the [band through .8965](THREE_CELL_D900_BAND_08965.md)
inside the second slab \(I_1=[.8955,.899]\) of the
[two-probe relative chord](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md).
The .8965 prices are the left endpoint data. At .898 the one-probe
exterior prices no longer cover the whole moment tree. Four small
first-head boxes get right reserves from two-probe prices instead.
Together with the earlier bands this gives unrestricted optimality
for every \(0<r\le449/500\).

As before, \(\beta=(x,y-x,-y)\) is the centered label moment of the
fixed physical D900 probe defined at .90, in descending label order,
and \(b=|\beta|\).

## Inner prices at .898

The single-probe chord SB1 of the .8965 band applies on
\(J=[.8965,.898]\subset I_1\) with debit below \(.0022167\,b^2\). The
twelve inner cells are those of the earlier bands, with reserves
measured at .898. The ball row is the .8955 scalar row with the
uniform lift \(d=101/1024\).

| Norm interval | Ordered moment angle | Reserve at .8965 | Reserve at .898 |
| --- | --- | ---: | ---: |
| \([0,.006]\) | All | .0336 | .0218 |
| \([.006,.012]\) | All | .0661 | .0673 |
| \([.012,.01675]\) | All | .0415 | .0433 |
| \([.0167,.019]\) | All | .0333 | .0348 |
| \([.01895,.020]\) | All | .0431 | .0452 |
| \([.01995,.0215]\) | All | .0463 | .0469 |
| \([.02145,.0235]\) | \(0^\circ\)–\(20^\circ\) | .0583 | .0581 |
| \([.02145,.0235]\) | \(20^\circ\)–\(40^\circ\) | .0565 | .0572 |
| \([.02145,.0235]\) | \(40^\circ\)–\(60^\circ\) | .0459 | .0467 |
| \([.02345,.02595]\) | \(0^\circ\)–\(20^\circ\) | .0349 | .0333 |
| \([.02345,.02595]\) | \(20^\circ\)–\(40^\circ\) | .0155 | .0141 |
| \([.02345,.02595]\) | \(40^\circ\)–\(60^\circ\) | .0137 | .0111 |

The checker verifies the SB1 inequality on all 21 norm-angle pieces
with minimum surplus above \(.0221\).

## One-probe exterior prices at .898

The .898 raw prices start from the .8955 prices at the new rate, with
the radial schedule redistribution and penalty raise of the .8965
band. The stored bank has 53 raw prices and 87 recipes. Nineteen
of the raw prices only lift the radial schedule uniformly. The other
34 also redistribute the schedule and raise the probe penalty. The
left bank is the stored .8965 bank with 57 raw prices, recomputed in
the same run.

Without the two-probe boxes the one-probe tree at .898 still has 100
failing leaves after five subdivision levels. Nearly all of them lie
in \(x\in[.125,.139]\), \(y\in[.062,.082]\) of the residual root 249,
and the right uppers there stop improving at probe penalty .95.

## Two-probe right reserves on first-head boxes

Let \((x_1,y_1)\) be the first-probe head and \((x_2,y_2)\) the
centered label moment of the second .920 Laguerre probe of the
[two-probe comparison](THREE_CELL_D900_JOINT_MOMENT_0920.md), in the
same label order. For a box
\(B=[x^-,x^+]\times[y^-,y^+]\) let \(T_0=B\cap\{y\ge x/2\}\). Every
first head satisfies \(y_1\ge x_1/2\).

**TB1.** Suppose that

1. directed caps \(q_k\cdot(x_2,y_2)\le h_k\) hold for every balanced
   width profile with \((x_1,y_1)\in T_0\), including the four axis
   directions;
2. a grid of squares covers the rectangle cut out by the four axis
   caps, and each square is split recursively into quarters until
   each piece \(W\) is either excluded or accepted;
3. an excluded \(W\) violates one cap \(q_k\cdot w>h_k\) at all four
   corners;
4. an accepted \(W\) carries a two-probe price whose directed replay
   at \(r\) gives
   \[
    S_r^{\rm arc}(p)-S_r(T_{\rm simplex})
     \le U_W+\sum_{a=1}^2\eta_a\cdot\beta_a
       +\sum_{a,b=1}^2\Theta_{ab}\,\beta_a\cdot\beta_b
   \]
   with \(\Theta\succ0\), and the right side is below \(-R_W\) at all
   vertices of \(T_0\times W\).

Then the aligned-arc gain at \(r\) is at most \(-\min_W R_W\) for
every balanced width profile with \((x_1,y_1)\in T_0\).

*Proof.* The first condition puts \((x_2,y_2)\) in the axis
rectangle, hence in some accepted piece, since a cap is linear and an
excluded piece contains no feasible point. The bound is convex in
\((\beta_1,\beta_2)\) because \(\Theta\succ0\), and the \(\beta_a\) are
affine in \((x_a,y_a)\). It therefore attains its maximum over the
polytope \(T_0\times W\) at a vertex. \(\square\)

The caps are the
[conditional head support](THREE_CELL_D900_CORNER_WINGS_0920.md)
bound with linear programming duals, integrated in directed
arithmetic. The price form is that of the
[complete far-corner comparison](THREE_CELL_D900_CORNER_COMPLETE_0920.md):
the joint inverse Gram with row \(c=.8\) and 64 radial modes, an
exactly balanced step residual template, and signed secant
integration. Its tail cap \(13/10^6\) at .898 exceeds the checked
radial tail. Each accepted piece has its own packet. The checker
replays the packet, asserts the support and quadtree conditions, and
returns the least reserve.

| First-head box | Accepted pieces | Excluded pieces | Least reserve at .898 |
| --- | ---: | ---: | ---: |
| \([.125,.1395]\times[.0625,.082]\) | 39 | 6 | .000693 |
| \([.0736,.0786]\times[.0788,.0823]\) | 38 | 11 | .000273 |
| \([.1040,.1085]\times[.1026,.1080]\) | 30 | 6 | .00119 |
| \([.1018,.1025]\times[.0861,.0867]\) | 32 | 10 | .000562 |

The first box contains the cluster of the residual root 249 where
the one-probe prices saturate. The grid squares have side \(.08\).
Only one square of the first box is split.

The packets were fitted on radial panels eight times finer than the
107 panels of the template. The directed replay takes the pointwise
supremum over the fine panels, and a coarse fit loses up to
\(10^{-4}\) there. None of the fitting enters the replay.

## Same-profile endpoint chords

Every leaf of the .892 root tree is an inner leaf (78), a cited leaf
(453), or is split into pieces. Pieces with all vertices in
\(x\ge.138\) or all in \(y\ge.125\) are cited as in the .8965 band.

A piece whose vertices all lie in one of the four boxes, with
\(y\ge x/2\), takes \(B\) equal to the box reserve. Every other piece
takes \(B=-U_{.898}>0\) from its one-probe right price. With
\(A=\max(0,-U_{.8965})\) from the stored .8965 bank, the checker
requires the absolute squared-rate chord
\[
 \Big(\sqrt{A/r_0}+\sqrt{B/r_1}\Big)^2>\frac{K}{2}\,(r_1^2-r_0^2)^2 .
\]
The right side is below \(4.54\cdot10^{-6}\). The chord holds for the
whole gain function of one profile. It does not matter that the
endpoint reserves come from different price families.

The remaining 1,199 leaves give 2,310 chord pieces and 65 further
cited pieces. Of the chord pieces, 614 use a box reserve: 542, 48,
17 and 7 in the four boxes. Every chord piece passes with least
slack above \(2.26\cdot10^{-6}\).

## Unrestricted optimality through \(449/500\)

The inner chord, the exterior tree and the two-probe boxes give
strict loss for every nonconstant width profile throughout (B3). The
cited first heads are strictly suboptimal for every angular
arrangement. As in the earlier bands, the equal-arc equality case and
the planar dimension reduction give unrestricted balanced simplex
optimality and uniqueness up to orthogonal transformations, label
permutations and null sets in every \(d\ge2\), now for every
\(0<r\le449/500\). The fixed-rate balanced low-influence voting
consequence follows on the same interval.
[Dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_band_slabs.py .8965 .898 --workers 12

The run evaluates the twelve inner cells at .898, the inner join,
the four two-probe boxes with 139 packets, the 57 left and 53 right
raw exterior prices, the mixed banks and the complete tree. It took
about 28 minutes with 14 workers.

One box receipt can be replayed alone:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_band_joint.py research/plurality-stability/three_cell_d900_band_08980_joint.json.xz --workers 12

[Band checker](check_three_cell_d900_band_slabs.py)
· [Two-probe box checker](check_three_cell_d900_band_joint.py)
· [Inner rational inputs](three_cell_d900_band_08980_inner.json)
· [Exterior receipt](three_cell_d900_band_08980_exterior.json.xz)
· [Two-probe box receipt](three_cell_d900_band_08980_joint.json.xz)
· [Band through .8965](THREE_CELL_D900_BAND_08965.md)
