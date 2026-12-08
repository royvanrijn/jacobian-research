# Complete D900 comparison through .8955

The independently aligned-arc gain relative to the simplex is
strictly negative for every nonconstant balanced width profile
throughout
\[
 [r_0,r_1]=[223/250,1791/2000]=[.892,.8955].
 \tag{B1}
\]
This is the first slab of the
[two-probe relative chord](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md).
The inner domain \(|\beta|\le.0259\) is joined by its single-probe
budget (TP4). The ordered moment tree outside the inner disk is
joined by the squared-rate deficit chord. Two existing first-head
covers on \([.892,.920]\) remove the western and northern parts of
the tree. Together with the
[right continuation](THREE_CELL_D900_RIGHT_CONTINUATION.md)
this gives unrestricted optimality for every \(0<r\le1791/2000\).

Throughout, \(\beta=\int\phi z\,d\nu\) is the centered label moment
of the fixed physical D900 probe defined at .90, written as
\(\beta=(x,y-x,-y)\) in descending label order, and \(b=|\beta|\).
It is the first probe \(\beta_1\) of the two-probe chord.

## Inner prices at .8955

Each inner cell at \(r_1\) uses a certificate of the same form as the
[continuous inner comparison at .892](THREE_CELL_D900_PARTIAL_INNER_0892.md).
The cells have the same norm intervals and ordered angle sectors.
The annular cells use the rank-one annular Gram
\((I-\tau pp^{\mathsf T})^{-1}\succeq\operatorname{gram}(w)\) with
\(w_j=1/(c_j-t_*)\) and the balanced radial residual prices. Each
schedule is redistributed over the radial knots rather than
lifted uniformly by the rate change. The ball keeps the scalar row
of the .892 ball, with each coefficient \(c\) replaced by
\(c+\tfrac{203}{2048}(1-c)\) and the tail raised to the
value needed at \(r_1\).

The directed margins below are in units of \(b^2\).

| Norm interval | Ordered moment angle | Reserve at .892 | Reserve at .8955 |
| --- | --- | ---: | ---: |
| \([0,.006]\) | All | .0094 | .0328 |
| \([.006,.012]\) | All | .027 | .0803 |
| \([.012,.01675]\) | All | .00507 | .036 |
| \([.0167,.019]\) | All | .000185 | .0439 |
| \([.01895,.020]\) | All | .0012 | .0506 |
| \([.01995,.0215]\) | All | .0064 | .0457 |
| \([.02145,.0235]\) | \(0^\circ\)–\(20^\circ\) | .042 | .0681 |
| \([.02145,.0235]\) | \(20^\circ\)–\(40^\circ\) | .0054 | .0599 |
| \([.02145,.0235]\) | \(40^\circ\)–\(60^\circ\) | .0039 | .045 |
| \([.02345,.02595]\) | \(0^\circ\)–\(20^\circ\) | .0205 | .0541 |
| \([.02345,.02595]\) | \(20^\circ\)–\(40^\circ\) | .0051 | .0396 |
| \([.02345,.02595]\) | \(40^\circ\)–\(60^\circ\) | .00136 | .0131 |

## Relative chord for the inner domain

Write \(u(r)=\sqrt{1-r^2}/r\). On the first slab TP4 uses
\((\tau',c')=(.7,.906)\) and \(\kappa_0=.0014\). Its chord debit is
\[
 \kappa_0\frac{\tau'}{1-c'}\,b^2=\frac{49}{4700}\,b^2 .
\]
Partition the norm intervals and the ordered-angle sectors by all
endpoints of both banks. On each piece use the best covering left
and right reserves \(a,b_+\). The checker verifies
\[
 \Big(\sqrt{u(.892)\,a}+\sqrt{u(.8955)\,b_+}\Big)^2>\frac{49}{4700}
\]
on all 21 pieces, with minimum surplus above \(.00101\).
By TP4 this gives \(X_r(p)<0\) on the open slab, and at .8955 since
the right reserve is positive, whenever \(0<b\le.0259\).

If \(b=0\) and \(X_r(p)\ge0\) for some \(r\in[r_0,r_1]\), the TP4
budget gives \(\int D_0|z|^2\,d\nu\le0\). As for TP1 with
\(\beta_1=\beta_2=0\), this excludes every nonconstant law.

## Retuned exterior prices

The exterior uses the same price form as the
[complete exterior comparison at .892](THREE_CELL_D900_EXTERIOR_0892.md):
a radial-angular price with cost \(c\), physical probe penalty
\(\tau\) and linear moment price \(\eta\), with leaf upper
\(c+\tau|\beta|^2+\eta\cdot\beta\). The .8955 bank has 62 raw prices
and 125 exact recipes. The recipes are permutations and oriented
mixtures, including mixtures with different probe penalties. The
mixture algebra and its directed Gram recheck are those of the .892
comparison. The left bank is the stored .892 bank, with 50 raw prices,
recomputed in the same run.

The raw .8955 prices start from the .892 prices at the new rate.
Their radial schedules are redistributed over the knots and their
probe penalties are raised where the moment vector allows it.
Raising \(\tau\) by \(\delta\) and recentering
\(\eta\mapsto\eta-2\delta b_p\) at the price's own probe moment
\(b_p\) changes the leaf upper by \(\delta|\beta-b_p|^2\) plus the
change of cost. This removes the two regions where the lifted
prices were nonnegative at .8955: the ring \(.0259\le b\le.0555\)
and a cluster near \(x\in[.073,.134]\), \(y\in[.062,.081]\).
The checker does not use the search. It recomputes every radial and
angular price integral at both endpoints with directed arithmetic.

## Same-profile endpoint chords

Every leaf of the .892 root tree is one of the following.

- Inner leaves, 78 of them, lie in the closed disk \(b\le.0259\)
  and are covered by the inner chord above.
- Cited leaves, 453 of them, have all vertices with \(x\ge.138\) or
  all vertices with \(y\ge.125\). Every partition with such a first
  head is strictly suboptimal throughout \([.892,.920]\), by the
  [western wedge and its joins](THREE_CELL_D900_FINAL_WESTERN_WEDGE_0920.md)
  and the [complete .125 strip](THREE_CELL_D900_FAR_WEST_125_0920.md).
- The remaining 1,199 leaves are split into 1,205 pieces.

On each piece the checker evaluates the stored left and right prices
on the exterior vertices and the exact edge-root boxes, using the
same exact clipping test as the .892 proof. It requires the right
upper to be negative, so the right reserve \(B\) is positive. With
left reserve \(A=\max(0,-U_{.892})\) the
[squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md) requires
\[
 \Big(\sqrt{A/r_0}+\sqrt{B/r_1}\Big)^2
   >\frac{K}{2}\,(r_1^2-r_0^2)^2 ,
\]
where \(K\) is the directed upper bound for the transformed simplex
curvature in \(s=r^2\) on 64 rate panels of \([r_0,r_1]\), after
subtraction of the second-degree cap \(C_2=137/500\).
The right side is below \(2.366\cdot10^{-5}\). Every piece passes
this absolute chord, with least slack above \(1.09\cdot10^{-5}\).
This gives strict loss on the open slab for every profile whose
moment lies in the piece, and at .8955 since \(B>0\).
The checker also has a relative fallback with debit
\(\tfrac{49}{4700}\max b^2\), which no piece needs.

## Unrestricted optimality through \(1791/2000\)

The inner chord and the exterior tree give strict loss for every
nonconstant width profile throughout (B1). The cited first heads are
strictly suboptimal for every angular arrangement. Equal circular
widths give the equal-arc equality case with a common orientation.
The planar dimension reduction for maximizers then gives
unrestricted balanced simplex optimality and uniqueness up to
orthogonal transformations, label permutations and null sets in
every \(d\ge2\) on \([.892,.8955]\). With the
[right continuation](THREE_CELL_D900_RIGHT_CONTINUATION.md) through
\(.89200002\) this covers every \(0<r\le1791/2000\).
The fixed-rate balanced low-influence voting consequence follows on
the same interval.
[Dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_band_08955.py --workers 12

The run evaluates the twelve inner cells at .8955, the inner join,
the 50 left and 62 right raw exterior prices, the mixed banks, and
the complete tree. It took about 15 minutes with 12 workers.

[Band checker](check_three_cell_d900_band_08955.py)
· [Inner rational inputs](three_cell_d900_band_08955_inner.json)
· [Exterior receipt](three_cell_d900_band_08955_exterior.json.xz)
· [Two-probe relative chord](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md)
· [Inner comparison at .892](THREE_CELL_D900_PARTIAL_INNER_0892.md)
· [Exterior comparison at .892](THREE_CELL_D900_EXTERIOR_0892.md)
