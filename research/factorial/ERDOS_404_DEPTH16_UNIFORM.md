# Uniform depth sixteen at prime 257

**Theorem (Uniform depth-sixteen lifting in eight factorial layers at 257).**
Put \(p=257\). For every positive \(N=p^{16}u\), subset sums in
\([N-8p,N)\), normalized by \((N-8p)!\), cover every residue modulo
\(p^{23}\). The statement includes all higher valuations of \(N\).

The computational proof joins three actual disjoint mask families
**five** digits above their common guard. This gives a complete
three-digit ideal at the top. The four projected digits in the
[earlier six-layer allocation](ERDOS_404_DEPTH16_FIRST_BOUNDARY.md)
would leave one digit unpaid. Adding two layers lets us move four
lower digits out of the terminal layer and use the 132 sites released
there in a second four-digit sumset.

## Physical allocation

Number the layers backwards. Layer \(i\) is
\([N-ip,N-(i-1)p)\), with offsets \(0,\ldots,256\).
For \(2\le i\le8\) reserve offsets
\(4,9,43,115,143,165,199,211,234\) as ordinary anchors.
In the table, a step \(a\to b\) means its legal sums contain
\(p^a\mathbb Z/p^b\mathbb Z\) in the eight-layer normalization.
At each step choose a witness for the difference between the target
and the actual earlier sum, retaining the carries.

| Step | Sites | Certificate |
|---|---|---|
| \(0\to7\) | Nine anchors in each of layers 8 through 2 | One digit per layer |
| \(7\to11\) | Layer 1, offsets 0–36 | Cyclic subset sums |
| \(11\to15\) | Nonanchors in layers 8 and 7 | 400,000 masks on each |
| \(15\to16\) | Nonanchors in layer 5 | 93,382 masks |
| \(16\to20\) | Nonanchors in layer 4 and offsets 37–168 in layer 1 | 140,000 and 950,000 masks |
| \(20\to23\) | Nonanchors in layers 6 and 3, first 240 nonanchors in layer 2, offsets 169–256 in layer 1 | Affine high fibre |

These allocations are pairwise disjoint. Different masks of a single
list are alternatives. No step uses a second copy of any earlier
cover. In particular the top step retains the final 88 offsets used
for pre-cancellation and does not use 81–168.

## Coverage through the twentieth digit

The embedding multiplier from layer \(i\) into the full window
has valuation \(8-i\), since \(v_p(N-d)=v_p(d)\) for \(0<d<8p\).
After division by that power, it is a unit. The ordinary sites have
residues \(j!\bmod p\) in local units. The
[mask decoder](verify_erdos404_depth16_lower.py) checks their
digit sets. The [lower replay](verify_erdos404_depth16_lower.cu)
checks the 37-site prefix in terminal units modulo \(p^4\) by exact
cyclic bitsets.

Compute the other lower sums at the polynomial specialization \(N=0\).
Every normalized factorial is an integral polynomial, so all digits
through precision \(p^{16}\) are unchanged for every \(u\). This
settles the first four steps. For \(16\to20\), work in local units.
At zero each accepted mask of layer 4 has local guard \(p^{12}\)
and each terminal mask has local guard \(p^9\). The embedding
valuations are 4 and 7, respectively. The local sum and its embedding
multiplier each change by a multiple of \(p^{16}\). In their product,
the change in the local sum gains at least four more powers, and
the change in the multiplier gains at least nine. Thus all the
projected shifts used at this step are static modulo \(p^{20}\).

For both four-digit sumsets the decoder checks the masks, site limits,
anchor exclusions and guard by integer arithmetic. Write \(m=p^2\).
For each low target \(x\bmod m\) and a left point \(a+mb\) in
standard limbs, the right list is indexed by \(x-a\bmod m\).
A right point there with high limb \(d\) marks
\(b+d+[a>x]\bmod m\). The replay starts each row with empty bits,
tests all words including the one-bit tail, and reports zero missing
residues out of \(4\,362\,470\,401\) in **each** sumset.
The layer-5 check finds all 257 digits directly.

The [terminal search](generate_erdos404_depth16_terminal132.cpp)
splits offsets 37–168 into four blocks of 33. A pair of blocks
first uses opposite residues modulo \(p\), then cancels modulo
\(p^4\). The residual key modulo \(p^5\) needs **41 bits**.
Joining two pairs on opposite keys gives a physical 132-bit mask.
Only the masks are used by the decoder, which recomputes every
retained sum from the factorial products.

## The final three digits at all parameters

Use the six-layer units of the
[paired middle construction](ERDOS_404_DEPTH16_FIRST_BOUNDARY.md#a-paired-middle-catalogue-for-reuse-across-the-depth-sixteen-progressions).
Put \(\omega=(N-3p)!/[p^3(N-6p)!]\). This unit is constant
modulo \(p^8\), since the undivided embedding polynomial changes
by a multiple of \(p^{16}\). The following three lists give
multiples of \(p^{13}\) in these units. After dividing by
\(p^{13}\omega\), each record has the form
\[
                       X+p^6uB\bmod p^8.
\]

* The layer-3 list uses guard \(p^{10}\) in three-layer units.
  The two streams at \(u=1,2\) use the same physical masks because
  the uncapped joins use only the lower ten digits. The
  [interpolation argument](ERDOS_404_DEPTH16_FIRST_BOUNDARY.md#replay-using-interpolation)
  permits pairing by a unique \(X\bmod p^6\). Check the two key
  multisets in every tile, discard **all** repeated keys, and
  interpolate the last two digits modulo \(m\). This retains
  4,129,891,602 records.
* For layer 2 use the index-matched capped streams at \(u=0,1\).
  The local guard \(p^9\) makes the slope divisible by \(p^7\)
  after normalization. The stable join proof gives the same
  physical indices on both sides, including ties. There are
  544,797,645 paired records.
* Layer 6 and the last 88 terminal sites give 387
  [compensated choices](verify_erdos404_prime257_depth16_mixed_auxiliary.py)
  in a fixed order by constant and slope. The layer-6 derivative
  guard is \(p^3\). The terminal contribution has derivative
  divisible by \(p^5\) in six-layer units. These are exactly the
  guards giving the stated affine form. Quadratic terms vanish
  modulo \(p^{21}\).

The [join and uniform checker](verify_erdos404_depth16_uniform_fibre.cu)
uses two limbs \(X=L+p^4H\). For each middle and compensated pair
it queries the early list at the complementary \(L\) modulo \(p^4\).
There are 210,836,688,615 queries. With the three subscripts suppressed,
put
\[
 T=\sum H+\frac{\sum L}{p^4}.
\]
The second term is an integer in \(\{0,1,2\}\). Keep \(p\mid T\).
After extracting \(p^5\) the rank of the triple is
\[
 x+p(a+ub)\bmod p^3,\qquad
 x=(T/p)\bmod p,\quad a=\lfloor T/p^2\rfloor\bmod m,\quad
 b=\sum B\bmod m .
\]
This test yields 776,633,387 records in 257 rows, with row counts
from 3,016,828 to 3,026,146. For each row and **every** \(u\bmod m\),
including zero, the bitmap of \(a+ub\bmod m\) is full.
There are \(p^5=1\,121\,154\,893\,057\) parameter and target
pairs and zero holes.

The resulting support contains all multiples of \(p^{18}\)
modulo \(p^{21}\) in six-layer units. Embedding into eight layers
multiplies by \(p^2\) times a unit. This proves the last line of the
table, and hence the theorem.

**Corollary (Anchored lower bound from uniform depth sixteen at 257).**
\[
 f(1,257)\ \ge\ J_{257}(257^{17})-1
 =363\,599\,377\,753\,747\,234\,444\,180\,318\,979\,443\,165\,200 .
\]
The window has \(J_{257}(8p-1)=7\). Use the
[uniform covers through fifteen](ERDOS_404_DEPTH15_UNIFORM.md)
and the theorem at all earlier jumps by aligned prefix induction.
At \(p^{17}\) the theorem supplies the first sixteen new digits.
The starting block keeps \(1!\) as in the
[initial prime-257 calculation](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes).
Legendre's formula gives \((257^{17}-1)/256-1\).

## The inherited-deletion seed and the next step

**Corollary (A protected polynomial seed and distinct depth-seventeen requests).**
In the [polynomial width construction](ERDOS_404_MATCHED_RESIDUALS.md#polynomial-widths-with-carries-in-the-old-start-coset),
freeze the last \(8p\) sites. In \([N-p^6,N)\) the depth-sixteen
cover works after up to 112 deletions per ordinary layer outside
that tail, provided they miss every interior reservation of depth
at least two. At every \(p^{17}\)-divisible boundary and every
target, one of the two depth-seventeen widths gives at least
\(2^{8253}\) distinct compatible carry requests with actual
predecessor witnesses under the same exclusions in the enlarged
window. Without deletions the bound is \(2^{27581}\).

Indeed, \(N-p^6\) is aligned and the interior endpoints have
depth at most five. At a depth-\(j\) endpoint with \(j\ge2\)
its distance from the left cut is at least \(p^j>jp\).
The reserved \(jp\) sites therefore fit. Induct on the prefix
ending at each multiple of \(p\) up to \(N-8p\). Ordinary steps
use [digit coverage after 209 deletions](ERDOS_404_PROJECTED_TERMINAL_ROWS.md).
At a deeper endpoint use its earlier cover, recomputing the
prefix only up to the start of that cover. Finally use the
untouched eight layers. This gives the claimed seed at the
full cap, without requiring the eight-layer certificate itself
to survive arbitrary deletions.

At depth seventeen the two widths are \(W=p^6+c p^2\) for
\(c=1,2\). The two-width resultant comparison in the cited
construction applies with \(s=2\), \(m_*=33024\) and
\(g=\lceil\min_c(J_p(W-1)+17)/2\rceil\).
It selects one width where distinct binary masks in the first
\(m_*\) positions differ modulo \(p^g\). The first 128 full
layers occupy 32,896 sites there. No interior reservation reaches
them, since the first endpoint of depth at least two is at
distance \(p^2\) and all such widths are at most \(6p\).

Put \(A=N-W\), \(B'=N-p^6\). The exact cost of reaching \(B'\) is
\[
 d=J_p(B')-J_p(A)=6+J_p(cp^2-1)=258c+4\le520 .
\]
Use 97 free sites per layer after 112 deletions, leaving at least
48 for ordinary correction. With no deletions use 248 free sites
and keep the nine anchors. Choose the largest class of free masks
modulo \(p^d\). Since \(p^{520}<2^{4163}\), the two exponents
follow from \(128\cdot97-4163\) and \(128\cdot248-4163\).
A single fixed correction mask pays the remaining low digits
through \(B'\), using the same prefix induction including the
protected jump at \(B'\). After division by \(B'!/A!\), the
requests stay distinct modulo \(p^{g-d}\), within the predecessor
precision \(J_p(W-1)+16-d\). Each has a legal witness by the seed.
Their **final** digits can still coincide. No uniform bound for
these matched final digits is proved here.

## Exact replay

Use GCC 13.3, CUDA 13.3 targeting the RTX 5080, CPython 3.12
and little-endian records. The large files are regenerable intermediates.
Allow about 130 GiB of scratch space for this replay and run the
large joins consecutively. Start with the two early directories
at \(u=1,2\) and the pre-cancellation file from the
[earlier replay](ERDOS_404_DEPTH16_FIRST_BOUNDARY.md#exact-replay).
Only the early generators and the terminal generator at offset 169
are required from that replay. The SHA-256 digests of the sequences
of 17 raw tile digests must match the earlier tables, respectively
d5f4e55125187a8942dcc9983d403d1de07248d96ae392fa0ed78c03ac287a3d
and c08192a6205dfc203cd51575d8732319dac4c9d81cf25efdee4fca5f47639d4a.

~~~sh
set -euo pipefail
src=research/factorial
work=.scratch/p257-depth16-first
d=$(mktemp -d .scratch/uniform16.XXXXXX)
compile=(g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp)
base="$src/generate_erdos404_prime257_width1285_depth14_palette_early.cpp"
for w in 8 7; do
  sed -e "s/width=5\*p/width=$w*p/" -e 's/j<12;/j<11;/' \
      -e 's|r1=guard>>6,r2=guard>>31,r3=(guard>>57)\*3/2|r1=guard>>7,r2=guard>>31,r3=guard>>56|' \
      "$base" > "$d/gen$w.cpp"
done
cp "$base" "$d/gen5.cpp"
sed -e 's/width=5\*p/width=4*p/' \
    -e 's|r1=guard>>6,r2=guard>>31,r3=(guard>>57)\*3/2|r1=(guard>>6)*118/100,r2=guard>>31,r3=(guard>>57)*6/5|' \
    -e 's/Word{1}<<29/Word{1}<<30/' "$base" > "$d/gen4.cpp"
for w in 8 7 5 4; do
  "${compile[@]}" "$d/gen$w.cpp" -o "$d/gen$w"
  "$d/gen$w" > "$d/bank$w"
done
"${compile[@]}" "$src/generate_erdos404_depth16_terminal132.cpp" -o "$d/terminal"
OMP_NUM_THREADS=4 "$d/terminal" 16 > "$d/terminal.txt"
python3 "$src/verify_erdos404_depth16_lower.py" "$d"
nvcc -arch=sm_120 -std=c++20 -O3 "$src/verify_erdos404_depth16_lower.cu" -o "$d/lower"
"$d/lower" "$d"
for u in 0 1; do
  "${compile[@]}" -DERDOS404_FIRST_DEPTH16_CORE=1 -DERDOS404_PROJECTED_EXTRA_DIGIT=2 \
    -DERDOS404_DEPTH16_STABLE_MIDS=1 -DERDOS404_DEPTH16_PARAMETER="$u" \
    "$src/generate_erdos404_prime257_width771_depth14_middle_projected.cpp" -o "$d/middle$u"
  "$d/middle$u" 34000000 8 > "$d/m$u" 2> "$d/u$u.log"
  python3 "$src/verify_erdos404_prime257_depth16_mixed_auxiliary.py" \
    "$work/pre-cancel.bin" "$d/a$u" --parameter "$u"
done
python3 "$src/verify_erdos404_depth16_stable_middle.py" "$d/u0.log" "$d/u1.log" --parameter 4
nvcc -arch=sm_120 -std=c++20 -O3 -Xcompiler=-fopenmp \
  "$src/verify_erdos404_depth16_uniform_fibre.cu" -o "$d/three"
OMP_NUM_THREADS=10 "$d/three" "$d/m0" "$d/m1" "$work/early" "$work/u2/early" \
  "$d/a0" "$d/a1" "$d/rows.bin"
sha256sum "$d"/{bank[4578],terminal.txt,m[01],a[01],rows.bin}
~~~

The lower masks come from the
[interval join generator](generate_erdos404_prime257_width1285_depth14_palette_early.cpp)
with the widths, guard exponents and radii above. The full raw
counts on layers 8, 7, 5 and 4 are 2,013,033, 2,011,362, 93,382
and 145,355. The terminal list has 988,286 masks. Only the prefixes
in the physical allocation table are used. The upper file
contains, for each successive row, its count followed by the
lexicographically sorted pairs \((a,b)\) with repetitions.
Each field is an unsigned little-endian 32-bit integer.

| File | SHA-256 |
|---|---|
| bank4 | 27351ec8cf5944f8b444000324952ef53f2342b8fe36a960bccec242539b2f1d |
| bank5 | c1746b4a7bbf95667cbbe8e96a95de9824f3561a33355d59ae28826f52f060e4 |
| bank7 | ba2be19b9d726b1524329e95a8928e5e6df4398bc34b93dd250fbf549f1e21dc |
| bank8 | 882a0ffd9b5422956422b03968b59eb0449741b1043f1080a18472e9c45e080f |
| terminal.txt | 5fbe07c77ba03ef7d9a86e802532fc0c06564f1ce5773b123c1a357fc2dc8ab4 |
| m0 | c5570c197e3001377c6517a8298ac54ee02618ab54c332cf161479ac565ecc52 |
| m1 | 8fcf868de81ef510e2df77a12b65903353b9b32ea5d804e7ae3fe1956c7cae0f |
| a0 | b70a22bfccd9150c67b52127b312ff2cd12d2242dfab600739fce2ed474354b4 |
| a1 | dc49c28950cae32e22bc9a6846ceaadc033ce8e0b36764518511e474034cccd5 |
| rows.bin | 1417db4cf92777fa911a057a793d438bb8dfbece931f7ff18cb9552a19c52e85 |
