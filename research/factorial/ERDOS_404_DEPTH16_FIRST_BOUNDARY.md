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
bound. The [eight-layer construction](ERDOS_404_DEPTH16_UNIFORM.md) covers all boundary parameters.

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

## Extending the progression by two independent terminal palettes

**Theorem (Depth-sixteen lifting on the first two boundary progressions at 257).**
The same \(1542\)-term window covers modulo \(p^{21}\)
at every \(N=p^{16}u>0\) with \(u\equiv1\) or \(2\pmod{p^2}\),
for \(p=257\). The auxiliary catalogue and the trailing
primary weights in their own normalization depend on only
these two parameter digits.

Keep the old trailing \(3p\) primary and two outer
palettes. Replace the depth-eight terminal anchor
by three pieces in the last \(p\)-site layer. Its
[depth-five base](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes)
uses offsets 0 through 80. The two disjoint
88-site sets at offsets 81–168 and 169–256 each
supply masks with local constant divisible by \(p^5\)
and a full three-digit support above that guard.
The first of these completes the terminal anchors
through depth eight. The second is available to
cancel the low constant of the new earliest masks.

For any mask in the second 88-site set, its embedding
multiplier \(R\) into the \(6p\)-site normalization
has \(v_p(R)=5\) and \(v_p(R')\ge4\) at zero,
because the multiplier contains five factors of
valuation one. Its local polynomial \(P_I\) has
constant divisible by \(p^5\). The derivative of
\(R P_I\) is therefore divisible by \(p^5\), and its
\(p^{16}u\)-term vanishes modulo \(p^{21}\).
Terms of degree at least two also vanish.
It supplies every constant shift divisible by \(p^{10}\)
modulo \(p^{13}\) with no boundary dependence at full
precision.

In the earliest layer find masks with constant
divisible by \(p^{10}\) and derivative divisible by \(p^3\)
at zero. For each, use one of the disjoint terminal
witnesses to make the combined constant divisible by
\(p^{13}\). After dividing by \(p^{13}\) and rescaling
by the inverse core embedding unit, the 387 combined
masks have upper values
\[
                    A+p^6u B \pmod{p^8}.
\]
Their \(A\bmod p^4\) labels are distinct and independent
of \(u\). This removes three parameter digits
from the auxiliary search. Literal factorial products
verify the two physical masks and the exact boundary
dependence at the sampled parameter classes.

Evaluate the 387 shifts and the widened early and middle
streams at the representatives \(u=1\) and \(u=2\). The
[core join](verify_erdos404_prime257_depth16_first_core.cu)
fills all \(4{,}362{,}470{,}401\) high ranks by the ninth
early shard at \(u=1\) and by the eighth at \(u=2\), including
the correct low-label carries. Each replay starts from an
empty bitmap and checks the resulting count on the host.
The two original outer palettes still supply the
four projected digits above \(p^{13}\). Their
projection uses only precision \(p^{16}\) in the
trailing \(5p\)-site normalization, and \(p^{16}\mid N\).
They remain disjoint from the primary and the two
new terminal sets.

At every \(u\equiv j\pmod{p^2}\) for \(j=1,2\), the
trailing \(3p\) weights agree modulo \(p^{18}\) with
their weights at \(jp^{16}\). Thus the corresponding
core stream remains valid in that normalization. The
auxiliary catalogue agrees by the displayed affine
formula. The core embedding unit is fixed modulo
\(p^8\), since the integral embedding polynomial at
the two boundaries agrees modulo \(p^{18}\) and has
valuation three. The anchors, projected palettes and
high corrections then work at every boundary in the
two stated classes. The interpolation replay below
adds two further classes.

### Anchorage after the second depth-sixteen boundary

**Corollary (The anchored lower bound after two depth-sixteen lifts at 257).**
\[
 f(1,257)\ge J_{257}(3\cdot257^{16})-1
 =4{,}244{,}350{,}713{,}078{,}761{,}491{,}566{,}307{,}225{,}440{,}970{,}799 .
\]
The two progressions cross the first two depth-sixteen
boundaries, \(257^{16}\) and \(2\cdot257^{16}\). All
intervening jumps have depth at most fifteen. Use the
uniform smaller covers at those jumps and the first fifteen
missing digits at \(3\cdot257^{16}\), where the next
depth-sixteen jump occurs. The value follows from
Legendre's formula.

### Replay of the two new palettes and core

Use the early and middle streams from the preceding
replay. The [terminal search](generate_erdos404_prime257_depth16_terminal_triples.cpp)
reconstructs and directly evaluates all \(p^3\)
physical witnesses for each 88-site set. The
[retained earliest masks](erdos404_prime257_depth16_mixed_auxiliary_masks.txt)
are sufficient for the [mixed auxiliary audit](verify_erdos404_prime257_depth16_mixed_auxiliary.py).
They can also be regenerated using the
[mixed search](generate_erdos404_prime257_depth16_mixed_auxiliary.cpp).
Use the same GCC flags and pass a fresh trace directory
with about 28 GiB available for the optional regeneration.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  "$src/generate_erdos404_prime257_depth16_terminal_triples.cpp" -o "$work/gen-terminal"
"$work/gen-terminal" 81 40 "$work/anchor.bin"
"$work/gen-terminal" 169 40 "$work/pre-cancel.bin"
python3 "$src/verify_erdos404_prime257_depth16_mixed_auxiliary.py" \
  "$work/pre-cancel.bin" "$work/mixed-shifts.bin" --affine-output "$work/affine.bin"
OMP_NUM_THREADS=12 "$work/core" \
  "$work/middle.bin" "$work/early" "$work/mixed-shifts.bin" "$work/mixed-core.bin"
~~~

| Replay file | SHA-256 |
|---|---|
| Terminal anchor menu | 78f2f054c321d5a33d43813ea086471923584ab7c21d84b6e9ecd18de494da8d |
| Terminal cancellation menu | 24180c8e9b9d90eb0447a86817b409e6e132b7ae47bb548e57aede08ea5d1197 |
| Affine auxiliary points | 70d98b13cf550d890bf85d91bca438393b3e4cc78925a4f095f317b19f692610 |
| Evaluated shifts at \(u=1\) | dc49c28950cae32e22bc9a6846ceaadc033ce8e0b36764518511e474034cccd5 |
| Completed high bitmap | 9c80c46ded6d51a2ff51a6ad29697eb64c180bde664147d58dc6aa7518031c73 |

For \(u=2\), set `ERDOS404_DEPTH16_PARAMETER=2` in both
generators. The early generator adds \(u p^6\) times the
lower limb modulo \(p^2\) in the quotient above the \(p^{10}\)
guard. The middle generator adds \(u p^2\) times its lower
limb modulo \(p\) in the quotient above its \(p^{14}\) limb. These are the
Taylor terms from the actual factor \(p^{16}u-(W-i)\);
the guard residues and the embedding unit are unchanged.
The literal product audit finds all 170 early samples
and verifies 5,452 middle masks at their logged stream
indices, at \(N=2p^{16}\). The new streams contain
4,129,950,648 early records and 544,797,409 middle records.
Each representative's streams use about 54 GiB. The
\(u=2\) run reuses the terminal menus and core checker.

~~~sh
mkdir -p "$work/u2/early"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  -DERDOS404_FIRST_DEPTH16_CORE=1 -DERDOS404_DEPTH16_PARAMETER=2 \
  "$src/generate_erdos404_prime257_depth15_first_early.cpp" -o "$work/u2/gen-early"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  -DERDOS404_FIRST_DEPTH16_CORE=1 -DERDOS404_DEPTH16_PARAMETER=2 \
  -DERDOS404_PROJECTED_EXTRA_DIGIT=2 \
  "$src/generate_erdos404_prime257_width771_depth14_middle_projected.cpp" -o "$work/u2/gen-middle"
"$work/u2/gen-early" "$work/u2/early" 2> "$work/u2/early.log"
"$work/u2/gen-middle" 34000000 8 > "$work/u2/middle.bin" 2> "$work/u2/middle.log"
python3 "$src/verify_erdos404_prime257_depth16_core_samples.py" \
  "$work/u2/middle.log" "$work/u2/middle.bin" "$work/u2/early-audit.bin" --parameter 2
"$work/audit-early" "$work/u2/early" "$work/u2/early-audit.bin"
python3 "$src/verify_erdos404_prime257_depth16_mixed_auxiliary.py" \
  "$work/pre-cancel.bin" "$work/u2/shifts.bin" --parameter 2
OMP_NUM_THREADS=12 "$work/core" \
  "$work/u2/middle.bin" "$work/u2/early" "$work/u2/shifts.bin" "$work/u2/core.bin" \
  > "$work/u2/core.log"
~~~

| Replay file at \(u=2\) | SHA-256 |
|---|---|
| Early shards | c08192a6205dfc203cd51575d8732319dac4c9d81cf25efdee4fca5f47639d4a |
| Middle stream | fb46fcd8a703482f62061427f7303bc030ded406b7404006f4270977bf54ad69 |
| Evaluated shifts | 4573f45da01436a7f64acf7aed54b7dd389ce32a479bf6bafb6c1dfff19dd8b8 |
| Completed high bitmap | 9c80c46ded6d51a2ff51a6ad29697eb64c180bde664147d58dc6aa7518031c73 |
| Recorded run log including timings | feb119a804dd3234e378d127328b752d87b879eecc93e76cde3db2899e75478d |

## Reusing early shards across boundary classes

**Theorem (Depth-sixteen lifting on four boundary progressions at 257).**
For every positive \(N=p^{16}u\) with
\(u\equiv0,1,2,\) or \(3\bmod p^2\), the \(1542\)-site
window covers modulo \(p^{21}\) in units of \((N-1542)!\).

The early root generator uses precisely the same physical
mask selections at every \(u\bmod p^2\). Its leaf lists
include every binary choice on the allocated sites. Its
three joins and its root condition depend on the centered
residues modulo \(p^{10}\), which are independent of \(u\)
since \(N=p^{16}u\). Sorting can change the order within
a residue class, but each join visits every matching
pair. Its list sizes passed as reserves are memory
capacities. They do not limit the emitted masks.

The quotient of each such mask by \(p^{10}\), reduced
modulo \(p^8\), is affine in \(u\) with slope divisible
by \(p^6\). Its low six digits are a common key in the
two archives at \(u=1,2\). For any key occurring once,
the same physical mask occurs in both streams. Interpolate
its final two digits from these two values and omit all
repeated keys. The [core checker](verify_erdos404_prime257_depth16_first_core.cu)
verifies that the sorted key multisets agree in each
tile used, and processes each interpolated tile without
writing a new early archive. No interpolation is used
for the middle lists, whose size limits can change the
retained masks at different parameters.

The integer interpolation fixture exercises a wrap
in the varying limb, a repeated key to omit and two
different parameter classes. The literal audit of 170
early masks checks the affine values separately. The
middle replay still checks 5,452 masks at their logged
stream positions for each newly generated middle list.

The replays at \(u=0\) and \(u=3\) cover all
\(4\,362\,470\,401\) high ranks by the ninth and eighth
early tiles, respectively. The case \(u=0\) uses polynomial
evaluation at zero and represents positive boundaries
divisible by \(p^{18}\). The middle guards, high ranks,
and compensated shifts agree throughout each progression,
by the same modulus comparison as for \(u=1,2\). The
independent anchors and outer palettes are unchanged in
this application of the depth-sixteen composition.

**Corollary (The anchored lower bound after three depth-sixteen lifts at 257).**
\[
 f(1,257)\ge J_{257}(4\cdot257^{16})-1
 =5{,}659{,}134{,}284{,}105{,}015{,}322{,}088{,}409{,}633{,}921{,}294{,}399 .
\]
The three exact depth-sixteen boundaries before
\(4p^{16}\) are covered by \(u=1,2,3\). All intervening
jumps have depth at most fifteen. Use the all-divisible
depth-fifteen cover to supply fifteen of the sixteen
digits at \(4p^{16}\), and then use Legendre's formula.

### Replay using interpolation

Use the two earlier replays' early directories as
shown below. The compilation of the CUDA checker is
unchanged. For \(u=0,3\) only the middle file and
the evaluated shift file are new.

~~~sh
for u in 0 3; do
  run="$work/u$u"
  mkdir -p "$run"
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    -DERDOS404_FIRST_DEPTH16_CORE=1 -DERDOS404_DEPTH16_PARAMETER="$u" \
    -DERDOS404_PROJECTED_EXTRA_DIGIT=2 \
    "$src/generate_erdos404_prime257_width771_depth14_middle_projected.cpp" -o "$run/gen-middle"
  "$run/gen-middle" 34000000 8 > "$run/middle.bin" 2> "$run/middle.log"
  python3 "$src/verify_erdos404_prime257_depth16_core_samples.py" \
    "$run/middle.log" "$run/middle.bin" "$run/early-audit.bin" --parameter "$u"
  python3 "$src/verify_erdos404_prime257_depth16_mixed_auxiliary.py" \
    "$work/pre-cancel.bin" "$run/shifts.bin" --parameter "$u"
  OMP_NUM_THREADS=12 "$work/core" \
    "$run/middle.bin" "$work/early" "$run/shifts.bin" "$run/core.bin" \
    --interpolate "$work/u2/early" "$u"
done
~~~

| Replay input or output | \(u\) | SHA-256 |
|---|---:|---|
| Middle stream | 0 | e576f13ddac4f26c51814406fdf0a0db2f9e3450d340f70a5a1c99b8e854d51f |
| Middle stream | 3 | 0d6446be28aa3a007e4ff3de8434cd60eef488af28f824cc5b7477cef2a45074 |
| Evaluated shifts | 0 | b70a22bfccd9150c67b52127b312ff2cd12d2242dfab600739fce2ed474354b4 |
| Evaluated shifts | 3 | 8be933130ba4a0d2726d74a7a16b3de8d64c4af54788e76176d074fbf13fed98 |
| Completed high bitmap | 0 and 3 | 9c80c46ded6d51a2ff51a6ad29697eb64c180bde664147d58dc6aa7518031c73 |

## A paired middle catalogue for reuse across the depth-sixteen progressions

**Theorem (Depth-sixteen lifting on the fifth boundary progression at 257).**
For \(p=257\) and every \(N=p^{16}u>0\) with
\(u\equiv4\bmod p^2\), the \(1542\)-site window before
\(N\) covers modulo \(p^{21}\) in units of \((N-1542)!\).

Use the same disjoint physical allocation as the
earlier progression replays. In the middle layer
the local guard is \(p^9\) and the evaluation
modulus is \(p^{17}\). All four stages of the
capped middle join test congruence keys below
\(p^{16}\) in the original local units, so the
keys are independent of \(u\). In the opt-in
paired generator, resolve ties by the ordered
pair of physical child indices, without using
the higher limbs. Its leaf order enumerates the
same binary masks at \(u=0\) and \(u=1\).
Inductively both streams visit the same candidate
child pairs in the same order, since their keys,
tie-break indices and numerical caps agree. The
capped retained masks therefore agree at every
stream index, including repeated low labels.
The quotient of each middle mask at guard
precision is affine in \(u\) modulo \(p^8\),
with slope divisible by \(p^7\). The embedding
unit is constant at that precision. The two
evaluated streams consequently determine the
middle mask values at any parameter without
rerunning the joins for that parameter. This
pairing uses physical provenance even when the
coarse keys repeat.

For \(u=4\), the paired streams contain
\(544\,797\,645\) middle records. The verifier
checks the common low record data and the single
varying base-\(p\) digit as it evaluates the
records at the new parameter. The early records
come from the earlier interpolation at unique
low-six-digit keys. The compensated auxiliary
menu contains 387 shifts on its disjoint sites.
The exact sort and join marks all \(p^4
=4\,362\,470\,401\) high ranks. The uncovered
counts after the successive early tiles are
\[
  261252886,\ 15645296,\ 937043,\ 56346,\ 3404,\
                   195,\ 14,\ 2,\ 0 .
\]
The host then checks every rank bit. A separate
literal product audit checks the joint physical
mask indices and values for the same 5,452
middle masks at \(u=0,1,4\). The low anchors
and the two outer palettes fill the remaining
digits exactly as in the previous progression
proof. The same evaluated records and
compensated shifts are valid for every
\(u\equiv4\bmod p^2\) by their affine
guard precisions.

**Corollary (The anchored lower bound after four depth-sixteen lifts at 257).**
\[
 f(1,257)\ge J_{257}(5\cdot257^{16})-1
 =7{,}073{,}917{,}855{,}131{,}269{,}152{,}610{,}512{,}042{,}401{,}617{,}999 .
\]
The four boundaries \(p^{16},2p^{16},3p^{16},4p^{16}\)
are covered by the progression certificates.
Every intervening jump has depth at most fifteen.
Apply the all-divisible depth-fifteen cover to
the first fifteen digits of the jump at \(5p^{16}\)
and apply Legendre's formula.

### Stable paired replay

Here \(src\) is the factorial source directory and
\(work\) contains the depth-sixteen inputs from the
earlier replays, including the early directories
at \(u=1,2\) and the pre-cancellation bitmap.
Use a fresh scratch directory for the FIFOs.
The two middle streams can instead be retained
once as ordinary files for repeated parameter
checks. The replay used GCC 13.3.0, CUDA 13.3,
Python 3.12.3, and an RTX 5080.

~~~sh
set -euo pipefail
run=$(mktemp -d "$work/paired4.XXXXXX")
for u in 0 1; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    -DERDOS404_FIRST_DEPTH16_CORE=1 -DERDOS404_PROJECTED_EXTRA_DIGIT=2 \
    -DERDOS404_DEPTH16_STABLE_MIDS=1 -DERDOS404_DEPTH16_PARAMETER="$u" \
    "$src/generate_erdos404_prime257_width771_depth14_middle_projected.cpp" \
    -o "$run/middle$u"
done
nvcc -arch=sm_120 -std=c++20 -O3 -Xcompiler=-fopenmp \
  "$src/verify_erdos404_prime257_depth16_first_core.cu" -o "$run/core"
python3 "$src/verify_erdos404_prime257_depth16_mixed_auxiliary.py" \
  "$work/pre-cancel.bin" "$run/shifts4.bin" --parameter 4
mkfifo "$run/m0" "$run/m1"
"$run/middle0" 34000000 8 > "$run/m0" 2> "$run/u0.log" &
pid0=$!
"$run/middle1" 34000000 8 > "$run/m1" 2> "$run/u1.log" &
pid1=$!
trap 'kill "$pid0" "$pid1" 2>/dev/null || true' EXIT
OMP_NUM_THREADS=12 "$run/core" --affine "$run/m0" "$run/m1" \
  "$work/early" "$work/u2/early" "$run/shifts4.bin" /dev/null 4
wait "$pid0"
wait "$pid1"
trap - EXIT
python3 "$src/verify_erdos404_depth16_stable_middle.py" \
  "$run/u0.log" "$run/u1.log" --parameter 4
~~~

The evaluated shift stream has SHA-256
`f3b49edbb3522df2050e8f02e12ec1b05e530731ddaf3f62886f160d81c46609`.
The [literal auditor](verify_erdos404_depth16_stable_middle.py)
checks the same logged mask at each sampled index,
its guard, its derivative and its three literal
evaluations. The CUDA paired mode checks every
packed middle pair before joining. With output
set to an ordinary file, the completed rank
bitmap can be retained for later use.

The completed replay from these sources returned
zero missing ranks and the literal audit passed.
Its paired middle sample logs had SHA-256 values
c675a205a1c803776c2845432f8b4d962bd8da188dc0da46f044d1f6ec1486e4
and
6b1350066d6f018fb64ac56cad6dab970abee540a0dad796d146d8898d8b4a3c,
respectively.

## An adaptive switch at the two-digit cutoff

**Theorem (A uniform adaptive depth-sixteen switch at 257).**
At every positive \(N=p^{16}u\), two auxiliary choices
agree modulo \(p^{19}\) and differ by exactly \(p^{19}\)
times a unit in the \(1542\)-site normalization.
Both preserve the anchor guard \(p^{13}\). The switch
can be selected using \(u\bmod p^4\).

Use the earliest nonanchor sites and the terminal
pre-cancellation sites at offsets \(169,\ldots,256\)
of the last layer. All masks avoid the other anchors,
the outer palettes and the early and middle core
sites. They may use the same sites as the 387 mixed
auxiliary masks and are alternative choices for that
reservoir.

Relax the root join of the mixed-auxiliary search by
matching the centered constant modulo \(p^{10}\)
without matching the slope. Reconstruct the binary
mask through the disjoint leaf ranges. Its constant
is divisible by \(p^{10}\). Use the same terminal
pre-cancellation menu to raise that guard to \(p^{13}\).
The terminal addend's boundary term vanishes through
full precision, so the resulting normalized values
above the guard have the form
\[
                        A+p^3u B\pmod{p^7}.
\]
This precision suffices for detecting a difference
of valuation exactly \(19\) in the original units.

Group the choices by \(A\bmod p^3\) and compare pairs
whose slope difference \(\Delta B\) is a unit. Put
\(c=\Delta A/p^3\) using integer representatives.
There is a unique \(u_0\bmod p^3\) with
\(c+u_0\Delta B\equiv0\bmod p^3\).
At \(u=u_0+p^3t\) the pair agrees through \(p^{19}\).
After dividing the signed difference by \(p^{19}\),
its digit modulo \(p\) is
\[
                   (c+u_0\Delta B)/p^3+t\Delta B .
\]
This vanishes at one forbidden \(t\bmod p\). Two
pairs assigned to the same \(u_0\) with different
forbidden digits guarantee a usable pair for every
lift of \(u_0\).

The [adaptive replay](verify_erdos404_prime257_depth16_adaptive_switch.cpp)
uses the first 118,000,000 constant-root joins in the
first two trace tiles. It checks the traced centered
keys against reconstructed physical sums and verifies
every terminal cancellation entry. It finds two
different forbidden digits for **all 16,974,593**
residues \(u_0\), including zero, among 410,158,549
matched pairs, of which 408,561,928 have a unit slope
difference. The [compact physical
example](erdos404_prime257_depth16_switch_u0.txt) at
\(u_0=0\) passes the separate [literal mask audit](verify_erdos404_prime257_depth16_switch_masks.py).

This certifies one uniform two-choice component at
the desired cutoff. A high support whose omitted
shifts are repaired by these two options would still
have to be built on compatible sites. In particular
the switch and the older mixed auxiliary catalogue
cannot be added as independent reservoirs.

### Replay of the adaptive switch

Generate the terminal cancellation menu as before.
Reuse the traces of the mixed auxiliary search or
regenerate them with about 28 GiB of scratch space.
The verifier uses about 21 GiB of resident memory,
including the mapped traces.

~~~sh
mkdir -p "$work/mixed-trace"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  "$src/generate_erdos404_prime257_depth16_mixed_auxiliary.cpp" -o "$work/gen-mixed"
"$work/gen-mixed" "$work/mixed-trace" > "$work/mixed-masks.txt"
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  "$src/verify_erdos404_prime257_depth16_adaptive_switch.cpp" -o "$work/adaptive-switch"
"$work/adaptive-switch" "$work/mixed-trace" "$work/pre-cancel.bin"
python3 "$src/verify_erdos404_prime257_depth16_switch_masks.py"
~~~

The input digest is
fb85de85d3ea67bcda5351a32a93dd5d30755efab08efc59c19582809a5cbc04.
It hashes the raw input files concatenated in this
order: first traces 0 through 7, second traces 0
through 3, top traces 0, 1, 64, 65, and the terminal
cancellation catalogue.
