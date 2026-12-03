# The first depth-sixteen boundary at prime 257

**Theorem (Depth-sixteen lifting on the first boundary progression at 257).**
For \(p=257\) and every \(N=p^{16}u>0\) with
\(u\equiv1\bmod p^5\), the \(1542\)-term window
immediately before \(N\) covers modulo \(p^{21}\)
in units of \((N-1542)!\).

Work first at \(N=p^{16}\). Keep the physical site
allocation of the [depth-fifteen proof](ERDOS_404_DEPTH15_UNIFORM.md)
in the trailing \(5p\) sites. The outer two palettes
cover the four projected digits above their anchor
guard \(p^{12}\). They work here because
\(p^{15}\mid N\). Embedding these sites multiplies
their normalized sums by \(p\) times a unit.
Thus their guards become \(p^{13}\) and their
projected support still covers all four digits.
The nine ordinary anchors of the new earliest
layer extend the old anchor coverage to \(p^{13}\).

## A complete high fibre from three disjoint reservoirs

Use the nonanchor sites of the new earliest layer
for an auxiliary palette. Its 369 masks each have
value divisible by \(p^{13}\) in the \(6p\)-site
normalization. Put
\[
  \omega=\frac{(N-3p)!}{p^3(N-6p)!}.
\]
It is a unit. Divide each auxiliary value by \(p^{13}\)
and multiply by \(\omega^{-1}\bmod p^8\) to put it in
the same units as the trailing primary masks. Literal
factorial products give \(8{,}559{,}390{,}321{,}712{,}921{,}720\)
for that inverse. The audit checks all 369 physical
masks, producing 369 distinct shifts with distinct low
four-digit labels.

Within the trailing \(3p\) sites, keep the same early
248 and middle 240 nonanchor sites as at depth fifteen.
Use the larger modulus \(p^{18}\) in this normalization,
retaining the quotients modulo \(p^8\) of sums divisible
by \(p^{10}\). The early list contains \(4{,}129{,}950{,}648\)
records. The middle layer uses a local guard \(p^9\)
and a local modulus \(p^{17}\). To embed its values
at \(N=p^{16}\), the generator uses the actual embedding
unit modulo \(p^8\). The value of that unit at zero is
\(-2\prod_{j=1}^{p-1}(-3p+j)\), and its boundary term is
a multiple of \(p^{15}\), so it is static at this
precision. The middle list contains \(544{,}797{,}462\)
records. Direct evaluation of the physical masks at
\(N=p^{16}\) checks 170 early samples and 5,452 middle
samples in the widened files.

Set \(P=p^4\). In each of the three lists, write the
stored quotient as \(\mathrm{lo}+P\,\mathrm{hi}\).
For an auxiliary shift \(t\), a middle point \(m\),
and an early point \(e\), require
\(e_{\rm lo}=-m_{\rm lo}-t_{\rm lo}\bmod P\).
Then the high rank of their sum is
\[
  e_{\rm hi}+m_{\rm hi}+t_{\rm hi}
      + \frac{e_{\rm lo}+m_{\rm lo}+t_{\rm lo}}{P}\pmod P .
\]
This carry is \(0,1,\) or \(2\). The lists use
disjoint sites, so each rank is a legal mask sum.

The [exact CUDA replay](verify_erdos404_prime257_depth16_first_core.cu)
sorts the middle list by its low label and visits the
early list in intervals of length \(2^{28}\) in that
label. For a fixed early interval \([L,R)\) and shift
\(t\), the eligible middle labels are a cyclic interval
of length \(R-L\) starting at \(-t_{\rm lo}-(R-1)\bmod P\).
For each eligible middle point it adds the ranks for
its exact early label. The bitmap starts empty.
After the first nine early intervals all \(4{,}362{,}470{,}401\)
high ranks are present. A separate host audit checks
every bit, including the unused bits in the last word.
A brute-force
fixture exercises zero labels, both positive carry
values, wrapped intervals, duplicate labels and 33-bit
coordinates.

Restoring the common unit \(\omega\) gives the whole
ideal \(p^{17}\mathbb Z/p^{21}\mathbb Z\) in the original
\(6p\)-site normalization. For any target use the
anchors modulo \(p^{13}\), the outer palettes through
\(p^{17}\), and then the three-reservoir correction for
the last four digits. Each factorial weight is an
integral polynomial in \(N\) in this normalization.
It has the same value modulo \(p^{21}\) whenever
\(N\equiv p^{16}\bmod p^{21}\), proving the claim
throughout the stated progression.

**Corollary (The anchored lower bound after the first depth-sixteen lift at 257).**
\[
 f(1,257)\ge J_{257}(2\cdot257^{16})-1
 =2{,}829{,}567{,}142{,}052{,}507{,}661{,}044{,}204{,}816{,}960{,}647{,}199 .
\]
Use the uniform covers through depth fifteen at all
shallower jumps, and the theorem at \(257^{16}\).
The next depth-sixteen jump is \(2\cdot257^{16}\).
The depth-fifteen cover supplies its first fifteen
missing digits. Legendre's formula gives the displayed
bound. Uniform depth-sixteen lifting remains open.

## Exact replay

Use GCC 13.3.0, CUDA 13.3.73 with target sm_120, and
CPython 3.12.3. The lists require about 54 GiB of
scratch space. The CUDA replay keeps the middle list
on the device and reads one early shard at a time.
The outer-palette and anchor dependency is the exact
[depth-fifteen replay](ERDOS_404_DEPTH15_UNIFORM.md#replay).

Each packed input is three little-endian 32-bit words.
For a value \(\mathrm{lo}+p^4\mathrm{hi}\) the words store
the two low limbs and the two remaining bits in
\((\mathrm{lo}\gg32)+2(\mathrm{hi}\gg32)\).
The early and middle generators use the same guarded
disjoint joins as before, with an additional base-\(p\)
digit. The middle weights at the leaves use limbs of
moduli \(p^{14}\) and \(p^3\). After matching the first
digit and separating the next two, the residual limb
fits a single 128-bit word. At final embedding,
multiplication modulo \(p^8\) uses two base-\(p^4\)
limbs so that no 128-bit product overflows.

~~~sh
set -euo pipefail
src=research/factorial
work=.scratch/p257-depth16-first
mkdir -p "$work/early"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  -DERDOS404_FIRST_DEPTH16_CORE=1 \
  "$src/generate_erdos404_prime257_depth15_first_early.cpp" -o "$work/gen-early"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  -DERDOS404_FIRST_DEPTH16_CORE=1 -DERDOS404_PROJECTED_EXTRA_DIGIT=2 \
  "$src/generate_erdos404_prime257_width771_depth14_middle_projected.cpp" -o "$work/gen-middle"
"$work/gen-early" "$work/early" 2> "$work/early.log"
"$work/gen-middle" 34000000 8 > "$work/middle.bin" 2> "$work/middle.log"
python3 "$src/verify_erdos404_prime257_depth16_auxiliary.py" "$work/shifts.bin"
python3 "$src/verify_erdos404_prime257_depth16_core_samples.py" \
  "$work/middle.log" "$work/middle.bin" "$work/early-audit.bin"
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  "$src/verify_erdos404_prime257_depth16_early_samples.cpp" -o "$work/audit-early"
"$work/audit-early" "$work/early" "$work/early-audit.bin"

nvcc -arch=sm_120 -std=c++20 -O3 -Xcompiler=-fopenmp \
  "$src/verify_erdos404_prime257_depth16_first_core.cu" -o "$work/core"
OMP_NUM_THREADS=12 "$work/core" \
  "$work/middle.bin" "$work/early" "$work/shifts.bin" "$work/core.bin"
~~~

The [retained physical masks](erdos404_prime257_depth16_auxiliary_masks.txt)
are sufficient for the replay. To regenerate them,
compile [the auxiliary search](generate_erdos404_prime257_depth16_auxiliary.cpp)
with the same GCC flags and pass it a scratch directory
for approximately 8 GiB of trace data. The search
used about 40 GiB of host memory.

| Replay input or output | SHA-256 |
|---|---|
| Early shards | d5f4e55125187a8942dcc9983d403d1de07248d96ae392fa0ed78c03ac287a3d |
| Middle stream | 7987b88b07b8883e6145ca9474769533030d1128c8934fee390b13e7cb0df48e |
| Auxiliary shifts | 9a3a50a31b26e7b4419a03c0fa24a8c9deb4323d1a4a7c058679d0677d65c27c |
| Completed high bitmap | 9c80c46ded6d51a2ff51a6ad29697eb64c180bde664147d58dc6aa7518031c73 |

The early-shard digest hashes the sequence of raw
32-byte SHA-256 digests of shards 0 through 16.
