# Direct D900 west-side comparison through .920

For the common [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md),
write the centered label moment vectors as \(\beta_a=(x_a,y_a-x_a,-y_a)\).
Order the labels by the first moment vector and keep that order at the
second probe. If the first head lies in
\[
           [.157,.172]\times[.093,.138],
\]
then every balanced width law has strictly negative aligned-arc gain
throughout \([.892,.920]\). This covers every compatible second head and
every ordinary angular realization.

This rectangle meets the
[west-low comparison](THREE_CELL_D900_WEST_LOW_0920.md) at \(x_1=.172\)
and the [western link](THREE_CELL_D900_WEST_LINK_0920.md) at \(y_1=.138\).
Together with the western link it covers
\([.157,.172]\times[.093,.196]\).

## Directed comparison

Use the [ordered first-head support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).
Divide each first axis into four intervals. Each first subrectangle uses
sixteen conditional support directions for the second probe, with balanced
linear prices integrated over the whole Gaussian radial measure. Split
each resulting second polygon by its interior grid lines of spacing
\(.012\). The receipt covers all 16,546 products.

Each product uses an exact continuum price or a dyadic mixture of prices.
The checker recomputes the radial and angular distances between the
oriented templates and uses the common form (APC2). The interval join
retains a separate .892 reserve at each first vertex and pays the
\(10^{-6}\) polar value allowance at both endpoints. The worst right
upper after these charges is below \(-2.21288\cdot10^{-5}\). The comparison uses the
same width law at the two endpoint rates and at each intermediate rate.

[Exact witnesses](three_cell_d900_west_side_0920.json.xz)
· [Directed checker](check_three_cell_d900_west_side_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_west_side_0920.py --jobs 6
~~~
