# The first depth-fifteen boundary at prime 257

**Theorem (Depth-fifteen lifting on the first boundary progression at 257).**
Let \(p=257\). At every positive \(N=p^{15}u\) with
\(u\equiv1\bmod p^2\), the \(1285\)-term window before
\(N\) covers all residues modulo \(p^{19}\) in units
of \((N-1285)!\).

Use the trailing \(771\) terms as the core. In its
normalization the depth-eight terminal anchor and
the two ordinary anchor sets cover modulo \(p^{10}\)
by the [depth-fourteen construction](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes).
The core primary uses spare sites in its first two
layers. The early layer uses all 248 nonanchor sites,
and the middle layer uses the first 240 nonanchor
sites in increasing order.

At \(N=p^{15}\), each retained primary mask has value
divisible by \(p^{10}\) in the core normalization.
Divide by \(p^{10}\), reduce modulo \(p^7\), and write
the result as \(x+p^3y\) with \(0\le x<p^3\).
Store an early result as \((x,y+\mathbf 1_{x\ne0}\bmod
p^4)\) and a middle result as \((-x\bmod p^3,y)\).
Matching the stored first coordinates ensures the
two original residues sum to zero modulo \(p^3\).
Their stored second coordinates add modulo \(p^4\)
with the low carry already included.

The [early generator](generate_erdos404_prime257_depth15_first_early.cpp)
takes exact centered integer joins with guard
\(G=p^{10}\). The three internal radii are
\(2\lfloor G/2^7\rfloor\), \(\lfloor G/2^{31}\rfloor\)
and \(\lfloor G/2^{56}\rfloor/2\) rounded down.
Leaves enumerate binary masks on disjoint site sets.
At each merge the centered lower residues are added
and a wrap by \(G\) is compensated in the upper
quotient. The final join takes opposite centered
residues. In the fixed-boundary build, the upper
quotient of each weight already includes
\(p^5\) times its derivative modulo \(p^2\).
The early stream contains \(4{,}129{,}950{,}648\)
records.

The [middle generator](generate_erdos404_prime257_width771_depth14_middle_projected.cpp)
uses the low-key joins from depth fourteen, with
15-site leaves and eight third-level target pairs.
The local guard in the middle layer is \(p^9\).
Its embedding multiplier at the negative
specialization has valuation one and unit
\[
             U=-2\prod_{j=1}^{p-1}(-3p+j)\pmod{p^7}.
\]
A local constant \(a\) divisible by \(p^9\) embeds
to \(pUa\) modulo \(p^{17}\). The derivative of the
embedding multiplier contributes zero to the
evaluation modulo \(p^{17}\) because of this guard.
The remaining derivative term is \(p^{16}U b\) for
local derivative \(b\bmod p\). This gives the
evaluated middle quotient modulo \(p^7\) and its
packed point. The middle stream contains
\(544{,}797{,}301\) records. Both streams use one
choice from each disjoint child at every merge, and
size caps only remove candidates.

The [CUDA replay](verify_erdos404_prime257_depth15_first_core.cu)
starts from the zero bitmap and sets bits from all
equal-label pairs in the processed chunks. Its
later passes skip pairs in low-bit classes containing
no remaining hole. This cannot add a bit or discard
a needed pair. After \(2{,}952{,}790{,}016\) early
records, the bitmap is full. Both the device and host
counts give zero holes. Thus the primary contains the
whole ideal \(p^{13}\mathbb Z/p^{17}\mathbb Z\) in
the core normalization.

The [physical sample replay](verify_erdos404_prime257_depth15_first_inputs.py)
checks the masks against the packed streams by
evaluating literal factorial products. The retained
[early masks](erdos404_prime257_depth15_first_early_samples.txt)
give 170 such checks, and the middle generator logs
5,452 more. The replay also verifies every bit of
the completed core bitmap on the host.

Embedding the core in the \(1285\)-term window has
valuation two. Its complete ideal therefore becomes
\(p^{15}\mathbb Z/p^{19}\mathbb Z\). The two new
ordinary anchor sets extend the independent lower
coverage from the core to \(p^{12}\).
The outer palettes from the depth-fourteen theorem
occupy the two earliest layers, disjoint from the
core and the anchors. Their guards are \(p^{12}\),
and their projections after division by this guard
depend only on \(N\bmod p^{15}\). The established
slope-219 palette subset and full late palette cover
all \(p^3\) such projections. Thus the anchors, the
two outer palettes, and the core correct the target
successively modulo \(p^{12}\), \(p^{15}\) and \(p^{19}\).

For \(N=p^{15}(1+p^2v)\), the core weights are
unchanged modulo \(p^{17}\) because they are integral
polynomials in \(N\). The embedding unit can vary
while still mapping a complete ideal onto the same
ideal. The outer projection remains covered, so
the proof applies to the whole stated progression.

**Corollary (A first-boundary lower bound at 257).**
\[
  f(1,257)\ \ge\ J_{257}(2\cdot257^{15})-1
  \ =\ 11{,}009{,}988{,}879{,}581{,}741{,}871{,}767{,}333{,}918{,}134{,}813 .
\]
Below \(2p^{15}\), the only jump larger than fourteen
is \(N=p^{15}\), crossed by the theorem. The
uniform depth-fourteen covers and the ordinary
covers handle all the others by prefix induction.
At \(2p^{15}\) the uniform depth-fourteen certificate
supplies the first fourteen of its fifteen missing
digits. Legendre's formula gives the displayed bound.

## Exact replay

Compile with GCC 13.3.0 and CUDA 13.3.73 with target
sm_120. The two streams take about 35 GiB of disk.
Use CPython 3.12.3 for the physical sample replay.

~~~sh
src=research/factorial
work=.scratch/p257-depth15-first
mkdir -p "$work"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  -DERDOS404_PROJECTED_EXTRA_DIGIT=1 -DERDOS404_FIRST_DEPTH15_CORE=1 \
  "$src/generate_erdos404_prime257_width771_depth14_middle_projected.cpp" -o "$work/middle"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  "$src/generate_erdos404_prime257_depth15_first_early.cpp" -o "$work/early"
nvcc -arch=sm_120 -std=c++20 -O3 -Xcompiler=-fopenmp \
  "$src/verify_erdos404_prime257_depth15_first_core.cu" -o "$work/core"
"$work/middle" 34000000 8 > "$work/middle.bin" 2> "$work/middle.log"
"$work/early" > "$work/early.bin" 2> "$work/early.log"
"$work/core" "$work/middle.bin" "$work/early.bin" "$work/core.bin"
python3 "$src/verify_erdos404_prime257_depth15_first_inputs.py" \
  "$src/erdos404_prime257_depth15_first_early_samples.txt" "$work/early.bin" \
  "$work/middle.log" "$work/middle.bin" "$work/core.bin"
~~~

| Replay file | SHA-256 |
|---|---|
| Middle stream | 95a4015019fd09c2dfbc7ae3bcf6fd009b26548121f9561a1875203be1c9b0c9 |
| Early stream | 82e0c4cb85b8bff0b8967a0616235cd7e044eab9fd2185d20e979ffa57c920cc |
| Complete core bitmap | 9c80c46ded6d51a2ff51a6ad29697eb64c180bde664147d58dc6aa7518031c73 |
