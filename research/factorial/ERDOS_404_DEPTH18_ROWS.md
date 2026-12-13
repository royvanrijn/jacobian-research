# The final digit above every prescribed label at depth eighteen

Take \(p=257\), \(N>0\) divisible by \(p^{18}\), and \(A=N-12p\).
Use \(A!\) units throughout unless indicated. The valuation of
\((N-1)!/A!\) is 11. Thus the full local question at eighteen
concerns \(p^{29}\), and a predecessor label specifies 28 digits.

**Theorem (Uniform final-digit majority and progression intersection at eighteen).**
For every \(b\bmod p^{28}\) the set
\[
  D_b=\{z\in\mathbb F_p:b+p^{28}z=\textstyle\sum_{i\in I} i!/A!
     \bmod p^{29},\ I\subseteq [A,N)\}
\]
has size at least **141**, increasing to **146** when \(p^{19}\mid N\).
It intersects every arithmetic progression of **26** terms with
nonzero step in \(\mathbb F_p\). Use any one representative for \(b\).

In fact fix any payment through \(p^{25}\) on sites outside the
two terminal nonanchor sets. The bounds hold with this payment
frozen, for every \(b\) extending that payment. The
[previous five-digit payments](ERDOS_404_MATCHED_GUARDS.md#all-guards-in-the-twelve-layer-window)
provide such a choice for every target.

This advances the calculation from all four low guard digits to
the **actual final digit at each matched request**. A majority implies
that every nonzero digit increment occurs between at least
\(2\cdot141-257=25\) ordered pairs of digit values, by intersecting
\(D_b\) with its translate. The two masks are alternatives. Their
difference need not be a binary sum.

## The last two layers

Layer \(j\) consists of positions \(N-jp+i\), \(0\le i<p\).
In layers 1 and 2 omit the anchor offsets
\(4,9,43,115,143,165,199,211,234\). A mask of the other 248 positions
has local polynomial
\[
 P_{j,I}(X)=\sum_{i\in I}\prod_{a=1}^{i}(X-jp+a).
\]
Write \(a_j=P_{j,I}(0)\), \(c_j=P'_{j,I}(0)\) for the corresponding
choice in each layer. Retain masks with \(p^{9+j}\mid a_j\).
Set
\[
 u=N/p^{18}\bmod p,\quad
 \omega=-\prod_{a=1}^{p-1}(a-2p),\quad
 L=a_1/p^{10},\quad R=\omega^{-1}a_2/p^{11},\quad
 B=\omega^{-1}c_2\bmod p .
\]
In \(p^{10}(N-p)!\) units the combined value is
\[
                  L+R+p^7uB \pmod{p^8}.
\]
Indeed layer one needs only its value modulo \(p^{18}\). Layer two
needs its value modulo \(p^{19}\), so just the linear term survives
beyond the constant. The ratio \((N-p)!/[p(N-2p)!]\) agrees with
\(\omega\) modulo \(p^{17}\), which suffices throughout. This retains
the \(u=0\) class.

Write \(k=p^4,\ d=p^3\). Match \(L+R=0\bmod k\) and record
\[
            (L+R)/k=x+dy\bmod k,\qquad 0\le x<d,\quad 0\le y<p.
\]
Every such pair preserves all 25 lower digits. In \(A!\) units its
value is \(p^{25}U(x+d(y+uB))\) modulo \(p^{29}\), where
\(U=(N-p)!/(p^{11}A!)\) is a unit. After the frozen payment, the
lower 28-digit request determines a unique \(x\bmod d\). Carry
from the chosen representative of \(x\), unit conversion and the
earlier payment act on \(y+uB\) by an invertible affine map of
\(\mathbb F_p\). This preserves cardinalities and permutes
progressions of a given length. The two masks occupy separate
layers, and neither uses a site of the earlier payment.

## Exact support and the largest missing progression

The [generator](generate_erdos404_depth18_pairs.cpp) gives the following
counts, with multiplicity up to the digit test.

| Objects | Count |
|---|---:|
| Layer one masks | 49,665,880,536 |
| Layer two masks | 668,550,612 |
| Pairs with the common four-digit guard | 7,611,071,394 |
| Distinct row and parameter tests | 4,362,470,401 |

For every \((x,u)\) the [verifier](verify_erdos404_depth18_rows.cpp)
forms the set \(Z_{x,u}=\{y+uB\bmod p\}\) over the matched pairs
in that row. The sums of the support sizes and the minima are

| Parameters | Sum | Minimum | Attained at \((x,u)\) |
|---|---:|---:|---|
| All | 818,207,399,745 | 141 | \((3\,060\,532,12)\) |
| Zero | 3,183,710,141 | 146 | \((5\,006\,356,0)\) |

The longest missing progression has length **25**. At
\(x=6\,702\,647,\ u=125\) one starts at 219 with step 122.
These extrema are for the retained catalogue. They give lower
bounds on what is achievable with unrestricted binary masks.

For the progression test it suffices to take steps \(t=1,\ldots,128\)
by reversal. In cyclic order \(0,t,\ldots,256t\), mark the starts
\(10jt\) for \(0\le j<26\). Consecutive starts have gaps at most ten,
including the wrap. Any run of at least 19 holes therefore contains
ten holes beginning at a marked start. Intersect the ten missing-digit
bitmaps at each such start, and extend every survivor in both directions
to its full run. Since the reported maximum is at least 19, this finds
the exact maximum. This completes the proof.

### How to reproduce the enumeration

In each layer put \(g=p^{9+j}\). A constant is stored as a centered
remainder modulo \(g\) and the corresponding quotient modulo \(p^8\).
For a new factor \(X+i-jp\), update the constant by multiplication
by \(i-jp\) and the derivative by \(c\mapsto a+(i-jp)c\) using
the old constant. Only layer two requires the derivative modulo \(p\).

Split the sorted eligible positions into eight consecutive pairs of
leaves of lengths 15 and 16. Enumerate their binary masks. At each
successive join retain sums of disjoint consecutive children whose
centered remainders have absolute value at most the indicated radius.
Here \(g_s=\lfloor g/2^s\rfloor\), rounding each displayed entry down.

| Layer | First join | Second join | Third join | Root |
|---|---:|---:|---:|---:|
| 1 | \(7g_5/4\) | \(g_{31}\) | \(2g_{57}/25\) | 0 |
| 2 | \(g_4\) | \(g_{31}\) | \(13g_{60}/10\) | 0 |

Only the first join can wrap modulo \(g\). The first two joins
carry the 31 and 62 leaf bits, respectively. The third reconstructs
both children's constants and slopes from those bits and checks
the centered remainder before storing the quotient and slope.
The root combines opposite remainders. These restrictions only
discard candidate masks.

Store each right root by \(R\bmod k\) and
\(p\lfloor R/k\rfloor+B\), reducing \(R\) modulo \(k^2\) first.
To multiply modulo \(k^2\), split the factors into base-\(k\)
limbs, discarding the product of the two high limbs. This avoids
overflow even though \(k^2\) exceeds \(2^{64}\). The inverse
uses exponent \(p^8-p^7-1\). Index in groups of eight keys with a
checked four-bit multiplicity per key. A left root has two child
quotients. If their low limbs sum to \(s\), the right key is
\(-s\bmod k\), so the total carry into the upper limb is
\([s>0]+[s>k]\). This accounts for both \(s=0\) and \(s=k\).
The three upper limbs plus this carry modulo \(k\) give \(x+dy\).
The output records pack the low 14 bits of \(x\) and the 17-bit
point \(y+pB\). The file index supplies the other bits of \(x\).

The verifier sets one bit per digit, counting duplicates once.
For \(0\le u<256\), \(v=y+uB\le65536\), so subtracting the quotient \(\lfloor v/256\rfloor\) from \(v\bmod256\) and adding 257
if negative gives the reduced digit. A variable 32-bit shift of
\(1\) by \(z-32j\) sets the bit in word \(j\), with unsigned
out-of-range shifts giving zero by the vector instruction.
The last parameter uses \(y-B\). The program checks all parameter
counts by scalar reduction every 1,024 rows. The progression scan
transposes 512 row and parameter masks at a time, padding with
complete masks so unused lanes have no holes.

Run from the repository root on little-endian Linux with GCC 13.3,
OpenMP, AVX-512F and AVX-512VPOPCNTDQ. Allow about 42 GB for
intermediate files and 48 GiB of RAM. Use an empty scratch directory
and allow at least 1,050 open files.

~~~bash
set -euo pipefail
src="$PWD/research/factorial"
mkdir -p .scratch
d=$(mktemp -d "$PWD/.scratch/matched18.XXXXXX")
cd "$d"
g++ -std=c++20 -O3 -march=native -fopenmp "$src/generate_erdos404_depth18_pairs.cpp" -o pairs
g++ -std=c++20 -O3 -march=native -fopenmp "$src/verify_erdos404_depth18_rows.cpp" -o rows
export OMP_NUM_THREADS=12
./pairs 2 right
sha256sum right
./pairs 1 right
./rows > counts
head -3 counts
grep '^minimum' counts
sha256sum counts
~~~

The SHA-256 digests are

~~~text
ac49ea2b347dc6730a0cc1b9b4f5da68dc5375870779f65aced7f4411806f1d3  right
bf4fd4183b9c996eadb086c836ee4988e119c0cca7693310cc3e3ffc484e4050  counts
~~~

For a partial run the verifier accepts a half-open interval of file
indices in \([0,1037)\). Parallel writes can permute records within a
file. This has no effect on the bitmaps or reported counts.

## What a failed target still requires

**Lemma (Growth of earlier alternatives inside a missing set).**
Let a nonempty terminal digit set \(Z\subseteq\mathbb F_p\) miss
at most \(m\) points, and suppose no progression in the complement
has more than \(R\) terms, with \(2\le R<p\). If a translate of
\(\sum_{i=1}^n\{0,d_i\}\), \(d_i\ne0\), avoids \(Z\), then
\[
 c_0=1,\qquad c_{i+1}=c_i+\left\lceil c_i/(R-1)\right\rceil,
 \qquad c_n\le m .
\]
Indeed each partial sumset \(S\) translated by the same amount is
inside the complement, including the sumset after adjoining
\(\{0,d\}\). In cyclic order of step \(d\), every run in \(S\)
has length at most \(R-1\), since the next addition extends it by
at least one. Each run contributes its distinct first point beyond
the run to \((S+d)\setminus S\). This proves the recurrence.

Apply the lemma to any prescribed predecessor label. Allow the
earlier payment to vary on the complement of the two terminal
nonanchor sets while keeping its value **fixed modulo \(p^{28}\)**.
Write \(V\) for the resulting alternatives in the last digit.
They can reuse each other's sites. If the requested lift fails,
a translate of \(-V\) lies in the holes of a single terminal set
in its corresponding digit coordinates. In particular

* \(V\) contains no 26-term progression of any nonzero step.
  Five independently usable binary choices with changes
  \(t,2t,4t,8t,16t\) for one nonzero \(t\) would suffice.
* For arbitrary nonzero changes, 54 independently usable choices
  suffice. With \(m=116,\ R=25\) the recurrence gives
  \(c_{53}=112,\ c_{54}=117\).

The same conclusions hold for other earlier payment classes that
can be paired with the requested label. One such successful class
suffices. The input requires actual simultaneous binary choices
when forming a sumset. The differences obtained by comparing two
terminal masks do not supply independent choices on the earlier
sites. The earlier guard calculation supplies multiple masks,
but leaves their last-digit variation at a common 28-digit label
uncontrolled. Thus the remaining binary lift at eighteen and the
all-depth induction are open.
