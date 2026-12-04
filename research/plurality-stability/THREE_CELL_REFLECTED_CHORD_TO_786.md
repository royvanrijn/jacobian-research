# The reflected join from \(0.784\) to \(0.786\)

Let \(X_r(p)\) denote the independent arc-envelope gain over the
simplex, and let \(B_r(p)\) be the relative flat-row normalization in
the checked endpoint at \(98/125\). The directed chord bound on
\([98/125,393/500]\) proves the following conditional comparison.
If every nonconstant balanced width profile satisfies
\[
 X_{393/500}(p)<-B_{393/500}(p)/4000 ,
\]
then the regular simplex is the unique balanced three-cell
Gaussian maximizer throughout that interval, up to orthogonal
maps, relabeling and null sets. The [stage-180 terminal proof](THREE_CELL_PROFILE_REFLECTED_JOIN_786.md)
verifies the right reserve. The resulting unrestricted lower
interval is \(0<r\le393/500\).

Use \(u=r/\sqrt{1-r^2}\) and put
\(B_*=\min(B_{98/125},B_{393/500})\) for the same physical
profile at both endpoints. The degree-six reflected curvature
bound applies because \(3u_+^2<5\). The replay verifies the
six lower-degree radial bounds at both rate anchors, the
joint angular bound \(61/10\), and the signed score curvature
on eight equal compact-coordinate slabs. It gives
\[
 X''(u)\ge-C B_*,\qquad C<8.917311290,
 \qquad \tfrac12 C(u_+-u_-)^2<.000315532501 .
\]
The two endpoint source pins and the checked left reserve
\(1/100000\) have the same normalization.
For \(t=(u-u_-)/(u_+-u_-)\), chord comparison bounds the gain by
\[
 B_*\left[-(1-t)/100000-t/4000
              +\tfrac12 C(u_+-u_-)^2 t(1-t)\right].
\]
The two reserve terms divided by \(t(1-t)\) are at least
\((\sqrt{1/100000}+\sqrt{1/4000})^2\), by a square
completion. The directed surplus exceeds \(.000044467499\).
The equal-width angular rigidity and planar dimension
reduction have their established scope.

The checker authenticates the existing left terminal receipt
and replays the chord arithmetic. It uses the separate left
terminal verification and the separately verified right reserve.

[Left terminal and join normalization](THREE_CELL_PROFILE_REFLECTED_JOIN_784.md)
· [Reflected curvature](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)

    .venv/bin/python -B research/plurality-stability/check_three_cell_reflected_chord_to_786.py
