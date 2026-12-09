# Complete D900 comparison through .8965

The independently aligned-arc gain relative to the simplex is
strictly negative for every nonconstant balanced width profile
throughout
\[
 [r_0,r_1]=[1791/2000,1793/2000]=[.8955,.8965].
 \tag{B2}
\]
This is the first part of the second slab \(I_1=[.8955,.899]\) of the
[two-probe relative chord](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md).
It uses the certificate form of the
[band through .8955](THREE_CELL_D900_BAND_08955.md), with the .8955
prices as left endpoint data. Together with that band this gives
unrestricted optimality for every \(0<r\le1793/2000\).

As there, \(\beta=(x,y-x,-y)\) is the centered label moment of the
fixed physical D900 probe defined at .90, in descending label order,
and \(b=|\beta|\).

## The single-probe chord on a subinterval

**SB1.** Let \(J=[r_0,r_1]\subseteq I_k\) for one of the four lower
slabs \(I_k\) of TP4, and let \(u(r)=\sqrt{1-r^2}/r\). If \(M_\mp\ge0\)
are endpoint reserves at \(r_0,r_1\) and
\[
  \Big(\sqrt{u(r_0)M_-}+\sqrt{u(r_1)M_+}\Big)^2
     >\kappa_k\frac{\tau_k'}{1-c_k'}
      \Big(\frac{u(r_0)-u(r_1)}{|u(I_k)|}\Big)^2 b^2,
\]
then \(X_r(p)<0\) on the open interval \(J\), and at each endpoint
with a positive reserve.

*Proof.* In the proof of TP2 and TP4 the budget for \(J_k\) and the
three curvature charges hold at every point of \(I_k\), hence on
\(J\). The scaled deficit therefore has second derivative in \(u\)
at most the same constant on \(u(J)\). The chord estimate on an
interval of \(u\)-length \(\ell\) pays that constant times
\(\ell^2/2\). On \(I_k\) this product is below
\(\kappa_k\tau_k'b^2/(1-c_k')\), and it scales with \(\ell^2\).
Minimizing over the relative position as in UC1 gives the claim.
\(\square\)

On \(J=[.8955,.8965]\subset I_1\) the debit is below
\(.00097942\,b^2\). The checker encloses \(u\) with directed
arithmetic.

## Inner prices at .8965

The twelve inner cells are those of the .8955 band, with the
schedules of the annular cells retuned at .899 and the reserves
measured at .8965. The ball keeps the .8955 scalar row with the least
uniform lift \(c\mapsto c+d(1-c)\), \(d\in2^{-11}\mathbb Z\), that
passes its scalar Gram at .8965. This is \(d=9/256\).

| Norm interval | Ordered moment angle | Reserve at .8955 | Reserve at .8965 |
| --- | --- | ---: | ---: |
| \([0,.006]\) | All | .0328 | .0336 |
| \([.006,.012]\) | All | .0803 | .0661 |
| \([.012,.01675]\) | All | .036 | .0415 |
| \([.0167,.019]\) | All | .0439 | .0333 |
| \([.01895,.020]\) | All | .0506 | .0431 |
| \([.01995,.0215]\) | All | .0457 | .0463 |
| \([.02145,.0235]\) | \(0^\circ\)–\(20^\circ\) | .0681 | .0583 |
| \([.02145,.0235]\) | \(20^\circ\)–\(40^\circ\) | .0599 | .0565 |
| \([.02145,.0235]\) | \(40^\circ\)–\(60^\circ\) | .045 | .0459 |
| \([.02345,.02595]\) | \(0^\circ\)–\(20^\circ\) | .0541 | .0349 |
| \([.02345,.02595]\) | \(20^\circ\)–\(40^\circ\) | .0396 | .0155 |
| \([.02345,.02595]\) | \(40^\circ\)–\(60^\circ\) | .0131 | .0137 |

The checker verifies the SB1 inequality on all 21 norm-angle pieces
with minimum surplus above \(.0255\). If \(b=0\) the TP4 budget
excludes every nonconstant law as in the .8955 band.

## Exterior prices at .8965

The exterior uses the price form and mixture algebra of the
[.892 exterior comparison](THREE_CELL_D900_EXTERIOR_0892.md). The
.8965 raw prices start from the .8955 prices at the new rate. Forty-eight
of them only lift the radial schedule uniformly. The other nine
redistribute the schedule and raise the probe penalty, with the
recentering of the .8955 band. The stored bank has 57 raw prices and
111 recipes. The left bank is the stored .8955 bank with 62 raw
prices, recomputed in the same run. A small cluster near
\(x=.129\), \(y=.067\), where the best uppers were within
\(1.3\cdot10^{-6}\) of zero, needs two more subdivision levels than
the rest of the tree.

## Same-profile endpoint chords

Every leaf of the .892 root tree is an inner leaf (78), a cited leaf
(453), or is split into pieces. A piece of a split leaf whose
vertices all have \(x\ge.138\), or all have \(y\ge.125\), is cited in
the same way. The covers of those first heads hold on all of
\([.892,.920]\):
[western wedge and its joins](THREE_CELL_D900_FINAL_WESTERN_WEDGE_0920.md)
and [complete .125 strip](THREE_CELL_D900_FAR_WEST_125_0920.md).

Every other piece has a stored left and right price. The checker
requires a negative right upper, so \(B>0\), and then the absolute
squared-rate chord
\[
 \Big(\sqrt{A/r_0}+\sqrt{B/r_1}\Big)^2>\frac{K}{2}\,(r_1^2-r_0^2)^2
\]
with \(A=\max(0,-U_{.8955})\), as in the .8955 band. The right side
is below \(1.968\cdot10^{-6}\). The remaining 1,199 leaves are split
into 1,745 pieces. Every piece passes the absolute chord, with least
slack above \(3.62\cdot10^{-5}\).

## Unrestricted optimality through \(1793/2000\)

The inner chord and the exterior tree give strict loss for every
nonconstant width profile throughout (B2). The cited first heads are
strictly suboptimal for every angular arrangement. As in the .8955
band, the equal-arc equality case and the planar dimension reduction
give unrestricted balanced simplex optimality and uniqueness up to
orthogonal transformations, label permutations and null sets in
every \(d\ge2\), now for every \(0<r\le1793/2000\). The fixed-rate
balanced low-influence voting consequence follows on the same
interval.
[Dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

The one-probe prices nearly saturate here. At .897 the same tuning
leaves 49 failing leaves, all in the cluster
\(x\in[.128,.132]\), \(y\in[.064,.075]\) of the residual root 249.

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_band_slabs.py .8955 .8965 --workers 12

The run evaluates the twelve inner cells at .8965, the inner join,
the 62 left and 57 right raw exterior prices, the mixed banks and
the complete tree. It took about 16 minutes with 12 workers.

[Band checker](check_three_cell_d900_band_slabs.py)
· [Inner rational inputs](three_cell_d900_band_08965_inner.json)
· [Exterior receipt](three_cell_d900_band_08965_exterior.json.xz)
· [Band through .8955](THREE_CELL_D900_BAND_08955.md)
· [Two-probe relative chord](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md)
