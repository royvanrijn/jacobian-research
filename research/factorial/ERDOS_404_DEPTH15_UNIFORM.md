# Uniform depth-fifteen lifting at prime 257

**Theorem (Uniform depth-fifteen lifting in five factorial layers at 257).**
For \(p=257\) and every positive boundary \(N\) divisible
by \(p^{15}\), the \(1285\)-term window before \(N\)
covers modulo \(p^{19}\) in units of \((N-1285)!\).

Use the same physical anchor and primary allocations as in
the [first-boundary proof](ERDOS_404_DEPTH15_FIRST_BOUNDARY.md).
The trailing \(771\) terms supply the core. In its
normalization the independent anchors cover modulo \(p^{10}\).

## A complete primary fibre after four projected digits

Put \(N=p^{15}u\). Keep both the constant and the
derivative in the expanded early and middle mask streams.
The exact core sum of an accepted mask, after division
by \(p^{10}\), has the form \(a+p^5u b\bmod p^7\).
The early derivative is stored modulo \(p^2\). The middle
derivative is divisible by \(p\); the packing formula
and the \(p^9\) local guard from the first-boundary proof
give its quotient modulo \(p\). All quadratic terms
vanish at this precision.

Join the streams with complementary low three digits of
\(a\). The nonzero early label contributes its ordinary
carry to the high constant. The sum divided by \(p^3\)
is then \(A+p^2uB\bmod p^4\). Retain only \(A\equiv0
\bmod p\) to match the fourth projected digit. The
resulting core value after division by \(p^{14}\) is
\[
                        A/p+p u B\pmod {p^3}.
\]
It lies in the row \(x=(A/p)\bmod p\). Within that row
check \((A/p-x)/p+uB\bmod p^2\) for each \(u\bmod p^2\).
This is the same two-digit affine check as at depth
fourteen, now applied to the smaller primary fibres.

The affine mode of the two generators writes records
as three little-endian 32-bit words. They contain the
matching label, the low word of the high constant, and
the remaining constant bit followed by the slope bits.
The early high constant includes the carry for a
complementary nonzero label. The middle label is its
negated low value, and its stored slope is divided by
\(p\). There are \(4{,}129{,}950{,}648\) early and
\(544{,}797{,}301\) middle records. The
[CUDA join](verify_erdos404_prime257_depth15_affine_core.cu)
processes the full streams and emits \(515{,}772{,}888\)
affine pairs in the four-digit projection, with
\(515{,}654{,}374\) distinct row-tagged ranks.
The [CPU row replay](verify_erdos404_prime257_depth14_rows.cpp)
checks all \(1{,}121{,}154{,}893{,}057\) pairs of
parameter and target. It finds zero holes.

The [literal product audit](verify_erdos404_prime257_depth15_affine_masks.py)
uses \(u=0,1,2,7\) to check the guard, carry and affine
coefficients of 170 retained early masks and 5,452
middle masks. The [stream sample check](verify_erdos404_prime257_depth15_affine_early_samples.cpp)
locates the early tuples despite the changed ordering
of equal lower joins. The middle samples are checked
at their recorded positions. The complete core ideal
is \(p^{14}\mathbb Z/p^{17}\mathbb Z\).

## The disjoint four-digit projected palette

Embed the core in the \(1285\)-term normalization with
valuation two. Its complete ideal becomes
\(p^{16}\mathbb Z/p^{19}\mathbb Z\). The independent
anchors of the two extra ordinary layers extend lower
coverage to \(p^{12}\). The two outer palettes are on
the spare sites in those layers and have guard \(p^{12}\).

Above that guard, project modulo \(p^4\). At the literal
base boundary \(N=p^{15}\), write an early palette value
as \(a\). At \(N=p^{15}u\) its projection is
\(a+p^3(u-1)b\bmod p^4\), where \(b\) is the derivative
modulo \(p\). The late shift is static at this
projection because its derivative is divisible by \(p\).
The [palette decoder](verify_erdos404_prime257_depth15_palette_points.py)
checks the physical masks and evaluates their constants
at the base boundary. The outer replay uses 93,382
distinct early points and 2,009,087 distinct late
projected values.

In each tile of lower labels modulo \(p^3\), the
[outer replay](verify_erdos404_prime257_depth15_outer_four.cu)
forms the exact \(p\)-bit set of top digits for every
early slope, including the low carry. For each
\(v=u-1\bmod p\), it rotates the slope-\(b\) set by
\(vb\) and takes the union. All \(16{,}974{,}593\)
lower labels have a full top set for every \(v\).
This verifies another \(1{,}121{,}154{,}893{,}057\)
parameter–target pairs with zero holes.
The bit rotations pass a basis test. At the previous
minimum raw-pair row \(12{,}240{,}673\), a direct CPU
replay agrees both for the full palette and with just
the most populated slope. The latter case leaves
52,685 holes.

For an arbitrary target, use the anchors to settle
the first twelve digits. The outer palette covers
the next four, and the complete core ideal covers
the final three. This works for every \(u\), including
zero modulo the effective periods.

**Corollary (The anchored lower bound after uniform depth fifteen at 257).**
\[
 f(1,257)\ge J_{257}(257^{16})-1
 =1{,}414{,}783{,}571{,}026{,}253{,}830{,}522{,}102{,}408{,}480{,}323{,}599 .
\]
Use the smaller uniform covers and the theorem to
cross every boundary below \(257^{16}\) by prefix
induction. The theorem supplies fifteen of the
sixteen new digits at \(257^{16}\). Legendre's
formula gives the displayed value.

## Replay

Use GCC 13.3.0, CUDA 13.3.73 with target sm_120, and
CPython 3.12.3. The affine streams take about 53 GiB
and the row files another 4 GiB. First generate the
two raw mask palettes as in the
[depth-fourteen instructions](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes).

~~~sh
set -euo pipefail
src=research/factorial
work=.scratch/p257-depth15-uniform
palette=.scratch/p257-depth14
mkdir -p "$work/rows"

g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  -DERDOS404_DEPTH15_AFFINE=1 "$src/generate_erdos404_prime257_depth15_first_early.cpp" \
  -o "$work/early"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp -DERDOS404_DEPTH15_AFFINE=1 \
  -DERDOS404_PROJECTED_EXTRA_DIGIT=1 -DERDOS404_FIRST_DEPTH15_CORE=1 \
  "$src/generate_erdos404_prime257_width771_depth14_middle_projected.cpp" -o "$work/middle"
"$work/early" > "$work/early.bin" 2> "$work/early.log"
"$work/middle" 34000000 8 > "$work/middle.bin" 2> "$work/middle.log"
python3 "$src/verify_erdos404_prime257_depth15_affine_masks.py" \
  "$src/erdos404_prime257_depth15_first_early_samples.txt" "$work/middle.log" \
  "$work/middle.bin" "$work/early-audit.bin"
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  "$src/verify_erdos404_prime257_depth15_affine_early_samples.cpp" -o "$work/early-audit"
"$work/early-audit" "$work/early.bin" "$work/early-audit.bin"

nvcc -arch=sm_120 -std=c++20 -O3 -Xcompiler=-fopenmp \
  "$src/verify_erdos404_prime257_depth15_affine_core.cu" -o "$work/core"
"$work/core" "$work/middle.bin" "$work/early.bin" "$work/evaluated" 0 0 "$work/rows"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  "$src/verify_erdos404_prime257_depth14_rows.cpp" -o "$work/check-rows"
"$work/check-rows" "$work/rows/row_"

python3 "$src/verify_erdos404_prime257_depth15_palette_points.py" \
  "$palette/palette_early.txt" "$palette/palette_late.txt" "$work/palette"
nvcc -arch=sm_120 -std=c++20 -O3 \
  "$src/verify_erdos404_prime257_depth15_outer_four.cu" -o "$work/outer"
"$work/outer" "$work/palette_low.bin" "$work/palette_late.bin" 0 16974593
~~~

| Replay input | SHA-256 |
|---|---|
| Early affine stream | 955d50d2c83c9e6b943a4e9880f28452bbb25273b57f89343d0751ff89f266f2 |
| Middle affine stream | 13735234c1398a9074d00543f69da43010e19509b0571cf4884680352e3a6bfe |
| Canonical affine rows | 083138cdfd8be1233ccc36d75f4386b111625c0f6f2b0d524b9e1eec3aefbc84 |
| Early palette coefficients | c61bf3dd5b6b2bd1a719e6dadce363349c05909945d1e9b8139d06c79e691908 |
| Late palette coefficients | dbb40a8caa2b9fe3c6f67b6718b41a20ba1b759709de7fdee274879b4480a7a2 |

The canonical row stream concatenates each row's
distinct count and its sorted unique ranks as
little-endian 64-bit words in increasing row order.
This removes the CUDA emission order from the digest.
