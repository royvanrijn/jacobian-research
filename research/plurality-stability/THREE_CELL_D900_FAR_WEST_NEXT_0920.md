# The complete \(.142\) upper-west D900 strip

For the common physical D900 probes, write their centered label
moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels at the
first probe and keep the same order at the second. Every balanced
measurable width law with ordered first head
\[
  (x_1,y_1)\in[.071,.106]\times[.142,.1485]
\]
has strictly negative independently aligned-arc gain throughout
\([.892,.920]\). The comparison includes every compatible second
head and every ordinary angular arrangement.
[Physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).

This gives strict comparison for **every** ordered first head
with \(y_1\ge .142\). The order inequality \(y_1\le 2x_1\)
forces \(x_1\ge .071\). For \(x_1\le .106\) the new rectangle
joins the previous floor at \(y_1=.1485\). For
\(.106\le x_1\le .124\), the previous floor already reaches
\(y_1=.142\). The remaining first-head columns enter the
far-west and western comparison at lower \(y_1\).
[Previous floor](THREE_CELL_D900_FAR_WEST_FLOOR_0920.md)
· [Far-west comparison](THREE_CELL_D900_FAR_WEST_0920.md)
· [Western extension](THREE_CELL_D900_WESTERN_EXTENSION_0920.md).

## Directed comparison

Split the first \(x_1\) range into four equal intervals and clip
each first rectangle to the ordered cone. Sixteen priced affine
support inequalities per first polygon enclose the second head.
The second domains are then subdivided on the .012 grid. The
receipt handles all 4,198 joint-head products. Two new continuum
prices and their common radial and angular Gram corrections give
a full cover, including all 45 products left open by the
previous price bank. The maximum charged upper is below
\(-2.12142\cdot10^{-5}\).
[Ordered support and common-price comparison](THREE_CELL_D900_LOWER_JOIN_0920.md).

The squared-rate chord uses the same width law at both endpoint
rates and allows \(10^{-6}\) polar value error at both endpoints.
The replay verifies the left prices and every charged upper on
the full strip. Twelve floating-point searches of the actual
aligned-arc objective on 84 panels found no positive profile over
this first-head rectangle. The best observed gain was
\(-.0136041\). These searches guided the price fit. The directed
continuum comparison imposes no panel restriction on the width
law.

[Exact witnesses](three_cell_d900_far_west_next_0920.json.xz)
· [Directed checker](check_three_cell_d900_far_west_next_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_far_west_next_0920.py --jobs 4
~~~
