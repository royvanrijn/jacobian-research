# A uniform eighteen-digit lift at 257

**Theorem (Uniform depth-eighteen lifting with 496 freely assignable nonanchors).**
Let \(p=257\), let \(N>0\) be divisible by \(p^{18}\), and put \(A=N-12p\).
Number the layers from the right, with layer \(j\) occupying
\([N-jp,N-(j-1)p)\). In each layer call offsets
\(4,9,43,115,143,165,199,211,234\) the anchors.
For every assignment of the **496 nonanchor bits in layers 9 and 10**,
binary sums of \(i!/A!\), \(A\le i<N\), cover all residues modulo
\(p^{29}\). This includes \(p^{19}\mid N\).

The decisive part is independent of the earlier witnesses. On the nonanchors
in layers 1 and 2 alone the retained masks cover
\(p^{25}\mathbb Z/p^{29}\mathbb Z\). Hence **any** disjoint earlier
payment through precision 25 can be frozen, including its higher digits.
The proof is an internal exact computation with the replay below.

## Disjoint payments

Since \(12p<p^2\), the starting valuation in layer \(j\) is \(12-j\)
in these units and the ending valuation in layer 1 is 11.
Subtract the prescribed bits at their actual values. At each step
pay the residual using an attainable multiple of the indicated
lower power, then subtract the entire chosen sum before continuing.

| Precision | Sites | Input |
|---|---|---|
| \(0\to12\) | Anchors in all twelve layers | [Ordinary digit cover](ERDOS_404_DEPTH17_UNIFORM.md#the-physical-sites-and-the-lower-payments) |
| \(12\to16\) | Nonanchors in 11, 12 | [First four-digit payment](ERDOS_404_DEPTH17_UNIFORM.md#the-physical-sites-and-the-lower-payments) |
| \(16\to20\) | Nonanchors in 7, 8 | [Second four-digit payment](ERDOS_404_DEPTH17_UNIFORM.md#the-physical-sites-and-the-lower-payments) |
| \(20\to25\) | Nonanchors in 3 through 6 | [Five-digit payment with \(j=3\)](ERDOS_404_MATCHED_GUARDS.md#all-guards-in-the-twelve-layer-window) |
| \(25\to29\) | Nonanchors in 1, 2 | Computation below |

The two four-digit tables work at every boundary divisible by \(p^{17}\).
In particular the first twenty digits require no masks on nonanchors in
layers 9 or 10. Only the second of the two five-digit tables is needed.
All additions within a witness have disjoint sites.

## Reduction to one parameter digit

Use the [terminal normalization](ERDOS_404_DEPTH18_ROWS.md#the-last-two-layers)
with new lists. For \(j=1,2\) take the local mask polynomial
\[
 P_j(X)=\sum_{i\text{ selected in layer }j}\prod_{t=1}^i(X-jp+t),
 \qquad a_j=P_j(0),\qquad c_j=P_j'(0).
\]
Require \(p^{9+j}\mid a_j\). Write
\[
 \omega=-\prod_{t=1}^{p-1}(t-2p),\quad
 L=a_1/p^{10},\quad R=\omega^{-1}a_2/p^{11},\quad
 B=\omega^{-1}c_2\bmod p .
\]
The combined value in \(p^{10}(N-p)!\) units is
\[
                  L+R+p^7uB \pmod{p^8},\qquad
                  u=N/p^{18}\bmod p .
\]
Layer 1 needs only precision 18 locally, so its constant suffices.
Layer 2 needs precision 19. Its linear term is \(p^{18}u c_2\)
at this precision and the higher terms vanish. The change of unit
uses \((N-p)!/[p(N-2p)!]\equiv\omega\bmod p^{17}\), since
\((N-p)/p\equiv-1\bmod p^{17}\) and all remaining factors are units.

Put \(k=p^4,\ d=p^3\). Match \(L+R=0\bmod k\) and write
\[
          (L+R)/k=x+dy\bmod k,\qquad 0\le x<d,\quad 0\le y<p.
\]
Write \(T_x\) for the distinct retained pairs \((y,B)\) at \(x\).
In the original units the contribution is
\[
         p^{25}U(x+d(y+uB))\pmod{p^{29}},\qquad
         U=(N-p)!/(p^{11}A!).
\]
The factor \(U\) is a unit. For the last payment it therefore suffices to check
\[
   \{y+uB\bmod p:(y,B)\in T_x\}=\mathbb F_p
       \qquad (0\le x<d,\ 0\le u<p).
\]
This test lets the pair depend on the target and the actual boundary.
There is no independence hypothesis on the catalogue entries.

## Exact enumeration

The [half-list generator](generate_erdos404_depth18_halves.cpp) uses
the list tree from the [smaller calculation](ERDOS_404_DEPTH18_ROWS.md#how-to-reproduce-the-enumeration).
The tree is a search filter. Probabilistic success bounds for uniform
independent inputs, such as [Theorem 1 of the integer tree analysis](https://arxiv.org/pdf/2410.06856#page=4),
do not apply to the factorial entries here.

In a layer put \(g=p^{9+j}\), \(m=p^8\). Store a constant as \(l+gh\)
with centered \(l\) and \(0\le h<m\), together with the slope modulo \(p\)
in layer 2. On multiplying by \(X-jp+i\) put \(w=i-jp\) and
\(a=\lfloor(wl+\lfloor g/2\rfloor)/g\rfloor\). Replace the triple by
\[
       (wl-ag,\ wh+a\bmod m,\ l+i c\bmod p).
\]
The initial triple is \((1,0,0)\). Constant addition uses the carry
from centering the low limb. All negative divisions in the generator's
product recurrence are implemented by adding \(2pg\) before dividing
by \(g\) and subtracting \(2p\) afterwards.

Read nonanchors in order and form 16 consecutive leaves of alternating
sizes 15 and 16. Each leaf lists every binary sum. Join neighbours
three times, at each join retaining centered low sums of absolute
value at most the corresponding radius
\[
  \lfloor g/8\rfloor,\quad
  \lfloor 3\lfloor g/2^{31}\rfloor/4\rfloor,\quad
  \begin{cases}550\,000& j=1,\\100\,000\,000& j=2.\end{cases}
\]
Only the first join can wrap. The first two joins retain the 31
and 62 bits of the chosen masks. At the third join the generator
reconstructs the exact sum from those bits before keeping the two
limbs and slope. This gives two sorted lists on disjoint halves of
each layer. Each output thus has a binary witness, even though
the final records need no mask indices.

| Layer | First half | Second half |
|---|---:|---:|
| 1 | 812,081,616 | 812,577,511 |
| 2 | 574,864,167 | 574,811,477 |

The [layer 2 index](index_erdos404_depth18_terminal.cpp) matches
opposite centered low limbs, giving 1,652,107,880 records.
Compute \(R\bmod m\) and \(B\) for each. The modular product uses
two limbs of base \(k\), omitting the product of the upper limbs
since \(m=k^2\). The inverse computed by Euler's theorem is checked
by multiplication. Retain the 1,620,206,176 records with
\(h_R=\lfloor(R\bmod m)/k\rfloor<2^{32}\) and \(B<256\).
For each key \(R\bmod k\) keep only the least \(2^{32}B+h_R\).
This gives **1,353,380,270 distinct keys**. Each block of 32 keys
stores its presence word and the total number of preceding keys.
The number of set bits preceding a present key in its word gives
the remaining offset into the array of five-byte records.

The [terminal checker](verify_erdos404_depth18_uniform.cu) streams
the layer 1 lists in opposite orders, discarding repetitions of an
identical half value. Opposite low limbs give **449,907,525,486**
combinations. Let \(s\) be the sum of the two least base-\(k\)
limbs of their high parts. Look up \(-s\bmod k\). For a present key
add the two upper limbs and \(h_R\), with the further carry
\[
                    [s>0]+[s>k]=\lceil s/k\rceil .
\]
This includes both \(s=0\) and \(s=k\). Reduce modulo \(k\) to get
\(x+dy\). The matched pair sets bit \(y+pB\) in row \(x\).

All arithmetic is integral. The largest low modulus \(p^{11}\)
is below \(2^{89}\) and \(m<2^{65}\). Products with a single
factor, base-\(k\) modular products and the packed join keys fit
the 128-bit computations. The layer 1 matching kernel uses
64-bit limbs for \(k>2^{32}\). Within each batch of 4,096
complementary low indices the GPU collects bit positions by
groups of 2,048 rows. Each group has a checked capacity of
131,072 entries. Even before this check, its atomic counter is
bounded by the sum, over matching low indices in the batch,
of the products of the two list sizes at that index.
The largest such sum is 1,681,056,818, below \(2^{32}\).
Different CPU threads write disjoint row groups. The last partial
word of a row has only one valid bit. Positions come from valid
points, so the unused bits stay zero.

For every row the GPU enumerates its set bits once, then one thread
per parameter tests the projected digits. If the shared cache of
9,350 points is exceeded, a thread still missing a digit reads the
whole bitmap. Thus truncating a cache cannot justify a successful
test. A separate count of the slopes at each fixed \(x,y\) sums
back to the total number of points.

| First row | Stop | Matches | Points | Fewest points in a row | Min slopes | Max slopes | Missing |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3,395,000 | 27,916,062,747 | 26,224,341,921 | 7,286 | 4 | 65 | 0 |
| 3,395,000 | 6,790,000 | 27,915,882,677 | 26,224,245,376 | 7,312 | 5 | 65 | 0 |
| 6,790,000 | 10,185,000 | 27,915,817,122 | 26,224,206,652 | 7,323 | 4 | 65 | 0 |
| 10,185,000 | 13,580,000 | 27,915,967,642 | 26,224,294,551 | 7,293 | 5 | 65 | 0 |
| 13,580,000 | 16,974,593 | 27,912,496,556 | 26,221,024,452 | 7,316 | 5 | 65 | 0 |

The row ranges are half-open. The 139,576,226,744 matches count
legal combinations before collapsing equal affine points. They give
131,118,112,952 distinct triples \((x,y,B)\). The last column counts
missing triples \((x,u,z)\) for the required digit \(z\).
The intervals jointly cover all \(p^3\) rows, hence all
\(p^5=1\,121\,154\,893\,057\) tests. This proves the terminal
claim and the theorem.

## What persists at the next depth

**Proposition (Multiplicity of terminal slopes above every depth-eighteen value).**
For \(p^{19}\mid N\), fix any earlier payment disjoint from the
terminal nonanchors. Prescribe any 29-digit label agreeing with
this payment through precision 25.
At the remaining four-digit request there are at least 4 distinct
terminal slopes \(B\). For the catalogue with one representative per
point \((x,y,B)\), at most 65 representatives match any such request.

Indeed \(u=0\) in the preceding computation. The residual after unit
conversion determines \(x,y\), and the number of slopes is precisely
the population of that column. The extrema in the table are calculated
over all \(p^4\) columns, including empty ones if there were any.

To see what the distinction between slopes and digits costs, retain
one actual pair of masks for each point and compute its \(L,R\) to
one additional digit. At \(N=p^{19}v\), in the same terminal units,
\[
     (L+R)/k + p^4 v B
       =x+dy+p^4(a+v B)\pmod{p^5}.
\]
Here \(a\) is the corresponding next constant digit, which is not
stored. The unit ratio used in \(R\) is still exact to the needed
precision, and the layer 1 linear term again vanishes. At the
prescribed \(v\) the values of \(a+vB\) can coincide. A lower
bound on the number of different slopes does not prevent this.

There is also a counting obstruction. To fill **all five** high
digits above a common 25-digit payment with this catalogue, each
fixed earlier translation gives at most 131,118,112,952 terminal values.
Even if the outputs were disjoint, at least nine earlier alternatives
would be necessary. In general, at depth
\(r\ge19\), the same restriction requires at least
\(\lceil p^{r-14}/\text{131,118,112,952}\rceil\) earlier translations.
Indeed the precision in the same window is \(11+r\), so a fixed
25-digit label has \(p^{r-14}\) extensions. This count allows different
earlier witnesses at different targets. It counts every distinct
translation used above that label. This restriction concerns one
fixed mask per point. Recovering other masks collapsed by the
index or changing the guard changes the count.

## From the local result to anchored sums

**Corollary (A matched law at eighteen and the anchored bound).**
At any \(p^{18}\)-divisible boundary and any fixed 28-digit request,
the assigned 496 bits may be kept while realizing a final digit
law of collision \(1/257\). Moreover
\[
 f(1,257)\ \ge\ J_p(p^{19})-1
 =24\,015\,375\,301\,257\,251\,087\,803\,665\,888\,273\,241\,618\,361\,106 .
\]

First fix all earlier payments through precision 25 for this request.
The next three digits determine \(x\) after rescaling, and multiplication
by a unit permutes the last digit. Choose one successful pair of
masks for each resulting digit, with probability \(1/257\). This
law is selected after matching. Its collision is not a claim about
uniform sampling of binary masks.

For the bound, use the [aligned induction through seventeen](ERDOS_404_DEPTH17_UNIFORM.md#matching-the-prescribed-digit)
and its initial block containing \(1!\). More explicitly, induct at
positive multiples \(Y\) of \(p\) below \(p^{19}\), seeking a prefix
strictly before \(Y\) whose sum is divisible by \(p^{J_p(Y)}\).
Use the old covers at depths through seventeen. At a depth-eighteen
endpoint use the preceding theorem, with a prefix for \(A=Y-12p\).
This is an earlier positive multiple of \(p\) beyond the initial block.
After dividing the prefix by \(p^{J_p(A)}\), invert the unit of
\(A!\) and request the negative residual. The difference in valuations
is \(11+18=29\). The prefix and appended mask have disjoint sites.
The induction chooses a prefix anew for each endpoint, so it requires
no simultaneous use of overlapping windows.

Finally at \(Y=p^{19}\) the same theorem pays 29 digits from the
start of the window, one fewer than \(J_p(Y)-J_p(Y-12p)\).
Legendre's sum gives \((p^{19}-1)/256-1\) for the stated bound.

The outstanding step is still a lift at every larger depth with
compatible earlier choices. The 496 free sites provide \(2^{496}\)
assignments above every predecessor request. They need not give
different last digits one precision later. A fixed number of active
terminal layers cannot suffice indefinitely for corrections preserving
a growing guard, by the [active layer bound](ERDOS_404_DEPTH17_UNIFORM.md#limits-of-the-construction-at-growing-depth).

## Replay

Run from the root on little-endian 64-bit Linux. The computation used
GCC 13, CUDA 13.3 and an RTX 5080. Allow 54 GiB of host memory,
roughly 11 GiB of free GPU memory and 35 GiB of scratch space when
dropping the two layer 2 intermediates after indexing. Retain the
index and both layer 1 files until the last command completes.

~~~bash
set -euo pipefail
export PATH=/usr/local/cuda/bin:$PATH
src="$PWD/research/factorial"
mkdir -p .scratch
d=$(mktemp -d "$PWD/.scratch/terminal18.XXXXXX")
cd "$d"
cc=(g++ -std=c++20 -march=native -O3 -Wall -Wextra -fopenmp)
"${cc[@]}" "$src/generate_erdos404_depth18_halves.cpp" -o halves
"${cc[@]}" "$src/index_erdos404_depth18_terminal.cpp" -o right
nvcc -arch=sm_120 -O3 -std=c++20 -Xcompiler=-fopenmp \
     "$src/verify_erdos404_depth18_uniform.cu" -o check
export OMP_NUM_THREADS=12
./halves 2 0
./halves 2 1
./right
unlink 2-0
unlink 2-1
./halves 1 0
./halves 1 1
sha256sum index 1-0 1-1
./check
OMP_NUM_THREADS=10 ./check 0 16974593 3395000
~~~

The three SHA-256 digests are

~~~text
f9fb3bc2d3dc76739c6df74a5270121711cea90f64e4dc4221be2d5e846ed072  index
9e07ec59a867b90b6ad0802b806eb53f6b6f9b5795e2bb0a162615762b677441  1-0
0027053b53ca7eb678e1266effc317a249f0c962d8464b503836d68ebecc02ef  1-1
~~~

In the search the first layer 2 half was generated to radius
187,732,480 and filtered to 100,000,000 before indexing.
The replay applies the smaller radius directly. This radius
only filters the final join on the same two sorted lists. The
surviving keys are recentered at the smaller radius in both cases.
The packet counter bound was also checked in a separate pass over
the two sorted layer 1 files. The replay checks it during the join.

With no arguments the checker compares 68 synthetic joins to
scalar arithmetic with 128-bit integers, including sums of low
limbs zero, \(k\) and above \(k\). It should then find exactly the
three deliberate omissions \((1,0,256),(2,37,123),(3,256,0)\)
in five control rows, possibly in a different order. Two rows
with omissions exceed the shared cache. The full invocation
uses half-open row bounds and a batch width. It requires zero
omissions in every batch.
