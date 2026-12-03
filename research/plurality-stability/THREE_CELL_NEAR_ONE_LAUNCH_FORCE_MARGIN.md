# Shorter near-one launch from the actual force tolerance

For \(e=\sqrt{2(1-\rho)}\), the area-alignment composition in (AA1)
continues to apply at \(e\le10^{-868}\) with a shorter microscopic
annular launch. Thus the same architecture gives unrestricted
three-cell simplex optimality and uniqueness for
\[
                        1-\tfrac12\,10^{-1736}\le\rho<1 .                   \tag{NT13}
\]
This change removes slack in the force budget that establishes the
launch annular graph. The later chart precision, weighted matching,
physical radius-nine comparison, and exterior confinement are those
already used in (AA1).

## The force accuracy needed for the annular graph

Keep the geometry and all normalizations of (CB3)–(CB4), (SC2), and
the sharper (FB2) binary windows. In particular keep
\(\Lambda=10^{-12}\), \(\alpha=10^{-20}\), \(\xi=10^{-54}\), and
the initial cut half-length \(H=10^4\).
The amplitude of the calibrated force at every launch tie is at
least \(1/100\), as in (CB4); the physical centers still lie in
\(B_2\). Write \(n_x\) for the actual pair normal and \(n_*\) for
the normal from the corresponding canonical launch cut.
If the sum of force errors is at most \(10^{-4}\Lambda\) then
\[
            |n_x-n_*|\le
           \frac{2\cdot10^{-4}\Lambda}{1/100}=\Lambda/50 .
\]
The usual normalization bound applies because the canonical force
is nonzero. This is the only use of the previous \(10^{-8}\Lambda\)
requirement in the launch crossing proof.

Let \(n_0\) be the launch-model oriented normal for this pair.
If \(|n_*-n_0|\ge\Lambda/4\), use the direction
\(v=(n_*-n_0)/|n_*-n_0|\) in the original crossing segment of
half-length \(R_{\rm a}/50\) centered at the model ray point
\(q+R_{\rm a}\tau\), where \(q\) is the launch model apex.
The two endpoint depths in the modeled phases are at least
\(\Lambda R_{\rm a}/400>\alpha R_{\rm a}\), and the spectator
is absent along the segment as in (CB4). Consequently the
actual endpoint labels are in descending order. But every
active zero there has \(v\cdot n_x\ge\Lambda/8-\Lambda/50>0\),
so every zero is a strictly upward crossing. This contradiction
gives
\[
                   |n_x-n_0|<\Lambda/4+\Lambda/50<\Lambda/3
\]
throughout the measured collar.

The normal graph in each arm rectangle
\([R_{\rm a}/5,21R_{\rm a}/5]\times[-R_{\rm a}/32,R_{\rm a}/32]\)
therefore retains all the conclusions of (CB4). Each normal
segment has the prescribed values at its ends, a unique
upward crossing, and no spectator. The slope bound follows
from the actual normal's normal component
\(1-|n_x-n_0|^2/2\) and its tangential component of size
at most \(\Lambda/3\). The slope is strictly less than \(\Lambda\),
and the height is at most \(\alpha R_{\rm a}\) by the same
two-sided inclusion. The three angular patches remain separated
because their rays are \(120^\circ\) apart and their normal
half-width is \(R_{\rm a}/32\) at tangent coordinate at least
\(R_{\rm a}/5\), with no change to the launch comparator.

For completeness the radial motion used for the good-shell cuts
has the same sign. The actual designated triple \(p\) obeys
\(|q-p|\le2\alpha R_{\rm a}\) in noise coordinates by (CB3).
Writing \(q+r\tau+g(r)n\) for a graph point, the derivative of
its squared radius about \(p\) is at least
\(2R_{\rm a}(1/5-2\alpha-3\alpha\Lambda)>0\).
At the two tangent endpoints its radius is between
\(r-3\alpha R_{\rm a}\) and \(r+3\alpha R_{\rm a}\).
These inequalities bracket \([R_{\rm a}/4,4R_{\rm a}]\).
Thus the three single transitions, corresponding angular labels,
and outward graph orientation used in (GS1)–(GS2) still hold.
Those estimates and (WP3)–(WP5) use the resulting graph and slope bounds.

## New scale and verification

In the initial seed use \(\theta_{\rm seed}=10^{-27}\), so
the first term of the short-cut force ledger is
\(720\theta_{\rm seed}H^2=7.2\cdot10^{-17}
<10^{-4}\Lambda\). The other force terms still fit this threshold
by exact rational arithmetic. The (SC1) and (FB2) support proof supplies the
seed with slope \(2\theta_{\rm seed}\); all seed endpoint
depths, subsequent doubled scales, and their terminal joins
are unchanged. In particular the shorter support satisfies
\(4U<R_{\rm a}/20\) and \(R_{\rm a}/10^4\ge100S_b\) at
\[
           R_{\rm a}=(401/100)\,10^{469}.
\]
The chart observation radius is \(10^{469}\), with its additional
disk radius \(10^8\); both fit within \(R_{\rm a}/4\).
The \(10^{-14}\) orientation tolerance used later in the
physical chart is from its separate calibration, and is
unchanged.

The proof (AA1) of (ST1) applies on the added decades
\(868\le n<1023\). At the larger noise endpoint it gives
\(d\le3\cdot10^{-301}\) and \(\sqrt d<5.5\cdot10^{-151}\).
These values still supply both physical patch depth tests
and the exact patch-area orientation tests. The selected
triple in (GS5) and the original cutoff \(80\) in (CF4)
give the pivot and pressure bounds with this new \(\sqrt d\).
They are used separately from the launch-model apex \(q\).

The amplified weighted shell error (WP5) is less than
\(49/50\) of the target strip width \(h=3\cdot10^{-54}\).
The comparison on the chosen good shell therefore gives the
same fitted regular tripod and the same exact pinning
hypotheses of (WP3). Use \(3\cdot10^{704}\) for the upper
bound on \(R_{\rm a}^{3/2}\) in that estimate. Its pinned cut
still satisfies \(\sqrt{\mathcal J}<17h\), and hence
\(1460(10^8)^2\,17h<10^{-33}\) gives (OL1) on every required
disk. The matching thus retains the actual weighted replacement
and moment estimates, without taking model alignment or balance
as new hypotheses.

As in (AA1), this gives the single oriented chart, the exact
signed-strip geometry and the gauge bound \(6\cdot10^{-9}\)
within (SP1). The independent exterior confinement hypotheses
still follow from (CF2) and (CF5). The noise condition
\(e\le10^{-4}\) of (R23) has ample slack. The same positive
comparison, equality case and dimension reduction prove the
stated endpoint. The balanced three-candidate low-influence
voting conclusion follows by the same transfer as in (AA1).
The weighted shell's pressure contribution is the limiting
constraint in this composition. Further tightening of the final
chart comparison inputs leaves that contribution intact. For \(e\le10^{-1023}\) one can use (ST2)
directly.

## Inherited proof and deterministic replay

From the repository root run

~~~sh
python3 research/plurality-stability/check_three_cell_near_one_launch_force_margin.py
~~~

The checker imports the canonical
area-alignment checker and reuses its scalar checks for initial
localization, weighted packing, the two phase-depth and area
patches, (SC1), and the final chart. It replays the launch with
the six explicitly changed numbers and checks the crossing,
slope and radial-motion constants separately. The imported
routine is matched at each replacement before evaluation.

[Canonical area-alignment proof](THREE_CELL_NEAR_ONE_AREA_ALIGNMENT.md)
· [Annular force and lens geometry](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md#explicit-annular-graph-collars)
· [Short collar](THREE_CELL_NEAR_ONE_SHORT_COLLAR.md)
· [Weighted pinning and shell](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)
· [Final relative comparison](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
