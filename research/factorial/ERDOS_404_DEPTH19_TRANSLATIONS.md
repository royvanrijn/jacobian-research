# Compatible translations at depth nineteen

Let \(p=257\), \(N>0\) with \(p^{19}\mid N\), and \(A=N-12p\).
Use \(A!\) units and the [depth-eighteen allocation](ERDOS_404_DEPTH18_UNIFORM.md).
The full modulus is \(p^{30}\), since \(v_p((N-1)!/A!)=11\).
A label means a residue \(b\bmod q\), \(q=p^{29}\). Write \(D(b)\)
for the attainable digits above it, using any fixed representative.
The 496 free sites are the nonanchors in layers 9 and 10. Layer \(j\)
starts at \(N-jp\) and ends just before \(N-(j-1)p\).
The nine anchor offsets in each layer are
\(4,9,43,115,143,165,199,211,234\).

We use these sites in two different ways. The first gives information
on \(D\) itself, near **each prescribed label**. The second controls
the input to the last two layers while allowing the full predecessor
label to be prescribed. The two constructions share sites and cannot
be added together. The lift through nineteen remains open.

## A rectangle of matched witnesses

**Lemma (Two walks with incompatible periods).**
Let \(p\) be an odd prime. In \(\mathbb Z/(pq)\) let a reserved support
project onto \(\mathbb Z/q\). For each coarse label choose one actual
representative \(T(b)\) from this support. On two other disjoint site
sets take walks with steps \(u_i^+-u_i^-\) and \(v_j^+-v_j^-\), each
endpoint of a step an actual mask sum in that set. Write \(U_i,V_j\)
for the respective partial sums starting at zero. Suppose
\[
           U_m=q\alpha,\qquad V_n=q\beta
\]
with \(\alpha,\beta\ne0\bmod p\). Walks repeat periodically in their
steps. Suppose there are no integers \(a,c\) with
\[
  1\le a\le m,\quad |c|\le n,\qquad a\beta=c\alpha\bmod p. \tag{1}
\]
Choose a mask of value \(P_{ij}\) for each cell, avoiding the reserved
sites and the four endpoint masks of that cell. Define
\[
   e_{ij}=u_i^-+v_j^- - U_i-V_j+P_{ij}\pmod q .
\]
For every \(b\), among the \(mn\) labels \(b+e_{ij}\) either at
least two cells supply three or more digits each or one supplies
at least four. Also every row and every column contains a cell
supplying at least two digits. All these counts use only four
actual corner witnesses in each cell.

**Proof.** Use the same representative at every occurrence of a
coarse label. Form the array in \(\mathbb F_p\)
\[
 f(i,j)=\frac{T(b-U_i-V_j)+U_i+V_j-b}{q}.
\]
It has changes \(\alpha,\beta\) over the two periods \(m,n\).
The partial sums need not be masks. Translating all four expressions
\(b+qf\) of cell \((i,j)\) by the **full** expression for \(e_{ij}\)
cancels the partial sums and gives precisely
\[
 T(b-U_{i+s}-V_{j+t})+u_i^{\pm}+v_j^{\pm}+P_{ij},
 \quad s,t\in\{0,1\},
\]
where the plus choice corresponds to 1. This proves legality. The
number of distinct corners is unchanged by the common translation.
A row or column of constant cells would contradict its nonzero
period change.

For a directed edge with colour change \(z\), record the integer
vector \(E(z)\) with \(E(0)=0\), \(E(k)\) the \(k\)-th basis vector
for \(1\le k\le(p-1)/2\), and \(E(-k)=-E(k)\). These edge vectors
are periodic. A square with at most two colours has zero vector sum
around it, since changes between those two colours alternate.

Suppose all squares but possibly one have at most two colours and
the exception has at most three. The exception also has zero vector
sum, since the total around the rectangle cancels by periodicity.
In a three-colour square a repeated colour at adjacent corners
would give three nonzero signed basis vectors, which cannot sum to
zero. A repeated colour at opposite corners gives a path followed
by its reverse, up to cyclic permutation. Thus in every square the
edge path has zero signed area in every coordinate plane.

Integrate the edge vectors on the rectangle starting at zero.
This is consistent by the zero sums on squares. Let \(H,K\) be the
bottom and left displacements, going right and up. The top and
right paths are translates of the bottom and left by \(K,H\).
In coordinates \(l,s\), summing the signed areas cancels all interior
edges. The outer area is \(H_lK_s-H_sK_l\), by the polygon area
formula on the two paths and their translated reversals. Hence
\(H,K\) are proportional. The linear map \(E(k)\mapsto k\bmod p\)
takes them to \(\alpha,\beta\), so they are both nonzero. Any
coordinate with \(H_l\ne0\) gives \(H_l\beta=K_l\alpha\bmod p\)
by the vanishing minors. Their absolute coordinate bounds are
\(m,n\), contradicting (1) after possibly reversing both signs.

A related commuting-cycle argument for graph homomorphisms is
[Wrochna, Corollary 3.5 and the following discussion](https://arxiv.org/pdf/1601.04551#page=9).
Here the colours have additive period changes and the target need
not be square-free. The signed-area argument above uses only the
local colour restriction.

The conclusion about three colours is sharp for abstract arrays
when \(m,n\ge2\) and \(\alpha\ne\pm\beta\). Start with
\(\alpha\lfloor i/m\rfloor+\beta\lfloor j/n\rfloor\) and subtract
\(\alpha\) just at simultaneous multiples of \(m,n\). Around the
origin the southwest and southeast squares each have three colours,
the other two have at most two, and elsewhere only the translates
of these crossings matter. Thus local colour constraints on two
walks cannot force a whole digit group. This example makes no
assertion about the values of factorials.

## Two walks on the free sites

**Theorem (Three final digits in a prescribed family of 42 labels).**
There are 42 distinct translations \(e_{ij}\bmod p^{29}\), all zero
modulo \(p^{15}\), depending on the boundary and independent of the
request. The conclusion of the rectangle lemma holds at every label
with \(m=7,n=6\). In particular in **every** fixed residue class
modulo \(p^{15}\), the proportions of predecessor labels with
\(|D(b)|\ge2\) and \(|D(b)|\ge3\) are at least \(1/6\) and \(1/42\).
The mean of \((|D(b)|-2)_+\) there is at least \(1/21\).

Use the [uniform cover through eighteen](ERDOS_404_DEPTH18_UNIFORM.md#disjoint-payments)
with all 496 free bits zero as \(T\). The [literal file](erdos404_depth19_walks.txt)
records each step as its positive and negative masks and then one
common payment per cell. Bit \(t\) refers to \(N-10p+t\). The
[checker](verify_erdos404_depth19_walks.py) computes the two coefficients
of every site in \((N-10p)!\) units. They start at \((1,0)\), and a
factor \(X-d\) gives the update \((a,b)\mapsto(-da,a-db)\).
It checks the following exact residues for the total step polynomials.

| Walk | Length | Distinct sites | Constant modulo \(p^{28}\) | Derivative modulo \(p^9\) |
|---|---:|---:|---:|---:|
| X | 7 | 102 | \(105p^{27}\) | 0 |
| Y | 6 | 94 | \(165p^{27}\) | 0 |

All 196 sites are disjoint between walks and lie on nonanchors in
layer 10. Since \(p^{19}\mid N\), evaluating leaves the totals
unchanged modulo \(p^{28}\). Multiplication by
\((N-10p)!/A!=p^2 U\) with \(U\) a unit gives periods \(105U,165U\).
The common unit cancels from (1), which the checker tests directly.
The coefficients in a total may have magnitude larger than one.
No vertex requires the sum of successive steps as a physical mask.

For each of the 42 cells the extra mask uses nonanchors in layers
9 and 10 disjoint from both signs of both steps in that cell.
A site used in another cell may be used again. The 42 expressions
for \(e_{ij}\) before multiplication by \(p^2 U\) vanish at zero
modulo \(p^{13}\) and are distinct modulo \(p^{19}\). These tests
transfer unchanged to every allowed \(N\), proving the asserted
precision and distinctness. The lemma gives at least seven cells
with two or more digits and a sum of at least two for the excess
over two. Averaging over \(b\) within any fixed class gives the
bounds since each translation permutes that class.

The walks were found by lattice reduction on the two congruences
at zero, then distributing signed coefficients over the steps.
The payments were found by joining binary lists against the 42
particular offsets. Only the displayed arithmetic and the supplied
masks are needed for verification.

## A quantitative extension to many walks

**Proposition (A bound using only the cells that can pay a prescribed label).**
Use any number of pairwise disjoint walks as in the lemma, of lengths
\(d_i\) and period changes \(\gamma_i\). Fix the starting label and
a desired label, which can differ. Suppose a fraction \(\theta\) of
the cells admit common payments, avoiding \(T\) and both signs of
each participating step, moving their corners to the desired label.
At that label all digits occur if
\[
 (p-1)\sum_{a=1}^{p-1}
      \prod_i \cos^2\!\left(\frac{\pi\|a\gamma_i/p\|}{d_i}\right)
   <\theta . \tag{2}
\]
Here \(\|x\|\) denotes distance to the nearest integer.
The statement holds at the prescribed boundary in any precision.

For each cell take the uniform probability law on its corners, with
multiplicity, using the array \(f\) above with a sum of all partial
walks. If a digit is absent its collision probability is at least
\(1/(p-1)\), hence its sum of squared nonconstant Fourier amplitudes
is at least \(1/(p-1)\). A missing requested digit forces this on
every payable cell, since a common payment just translates its law.

For fixed \(a\ne0\) the function \(\exp(2\pi i a f/p)\) has normalized
squared norm one on the rectangular period domain. Moving by \(d_i\)
in coordinate \(i\) multiplies it by \(\exp(2\pi i a\gamma_i/p)\).
The one-step translation in that coordinate has an orthogonal
eigenbasis of exponentials with frequencies
\((k+a\gamma_i/p)/d_i\), \(0\le k<d_i\). Averaging the identity and
one step has squared norm at most the corresponding cosine square
in (2). The product of these averaging operators gives the corner
averages. Thus the mean squared amplitude is at most the displayed
product, including all cells before testing payment. Summing proves
(2) by contradiction. This bound concerns actual binary witnesses
and requires no averaging over \(N\).

For example, at 257, 128 disjoint walks of length at most three
realizing all unsigned nonzero directions would suffice with
\(\theta\ge 376/1000\). Multiplication by \(a\) permutes the
directions. The following rational upper bound on the left of (2)
uses \(3.14<\pi\) and the cosine series on \([0,\pi/6]\).
\[
 256^2\prod_{k=1}^{128} (1-x_k^2/2+x_k^4/24)^2 <376/1000,
 \qquad x_k=314k/(300\cdot257).
\]
The replay checks this rational inequality. No such allocation or
payment fraction is claimed. In the actual two-walk certificate the
42 payments guarantee agreement only through digit 15, with the
first digit numbered 1. At a fixed full predecessor label at most
one of those 42 translations matches for any given start.

## Preserving an arbitrary request through precision 29

**Theorem (Every earlier translation in the first of the five remaining digits).**
On nonanchor sites of layers 3 through 6 alone, every multiple of
\(p^{21}\) is attainable modulo \(p^{26}\). Thus for **each** requested
label \(b\bmod p^{29}\) there are 257 earlier payments agreeing with
it modulo \(p^{25}\), supplying all possible digits in position 25
(numbered from zero). Every one of these payments can be kept
while the terminal nonanchors finish the match through \(p^{29}\).

Use the [ordinary anchors and first four-digit block](ERDOS_404_DEPTH18_UNIFORM.md#disjoint-payments)
through \(p^{16}\). Use the 496 sites together with the nonanchors
in layers 7 and 8 for the [five-digit payment through \(p^{21}\)](ERDOS_404_MATCHED_GUARDS.md#all-guards-in-the-twelve-layer-window).
This permits us to prescribe a **zero** incoming digit at position 20
for the next block. Freeze the entire lower payment. The computation
below gives all the required choices through \(p^{26}\). For each
one, subtract the actual earlier value. The [terminal cover](ERDOS_404_DEPTH18_UNIFORM.md#reduction-to-one-parameter-digit)
on layers 1 and 2 pays any remaining multiple of \(p^{25}\) through
\(p^{29}\), including here where \(p^{19}\mid N\).

There are at least \(257\cdot4=1,028\) matched physical witnesses per
label by the [slope count](ERDOS_404_DEPTH18_UNIFORM.md#what-persists-at-the-next-depth).
This counts witnesses. The matching can cancel the earlier variation
in the last digit, and slopes can coincide in value at the actual
boundary. The rectangle proof uses a different allocation to obtain
a lower bound on *different* final digits.

### A constant calculation for all boundaries

For \(j=3,4\), let \(a_j\) be the constant at zero of a local sum of
products \(\prod_{i=1}^t(X-jp+i)\) on selected offsets \(0\le t<p\).
Require \(g_j=p^{8+j}\mid a_j\). Write
\[
  U_j=p^{j-12}\prod_{i=jp}^{12p-1}(-i),\qquad
  h_j=U_j\,a_j/g_j\bmod p^6 .
\]
Then the actual contribution in \(A!\) units is \(p^{20}h_j\bmod p^{26}\).
Indeed the embedding product has valuation \(12-j\) and its normalized
unit is unchanged modulo \(p^{18}\) by substituting \(N\) for zero.
The variation of the local polynomial is divisible by \(p^{19}\),
so its contribution has valuation at least \(19+8\).

On layers 5 and 6 let \(F(X)\) be the sum of products already in the
common normalization. The [99 literal masks](erdos404_depth19_shifts.txt)
use bit zero at \(N-6p\) and increasing offsets. They were selected
from the [two-layer search](generate_erdos404_joint_pairs.cpp) with
arguments 6 and 15. The [integer decoder](verify_erdos404_depth19_shifts.py)
checks site exclusions and
\[
  F(0)\equiv p^{21}s\bmod p^{26},\qquad
  F'(0)\equiv216p^6\bmod p^7 .
\]
For \(N=p^{19}u\), the derivative contributes the **same**
\(216p^{25}u\) for every choice. Higher terms vanish. This includes
\(u=0\bmod p\). No other digits of the parameter enter the computation.

Put \(m=p^5\), \(\lambda=12111\), \(o=380945706194\). These are a
unit multiplier and a common origin chosen to reduce memory use.
Set \(L=\lambda h_3\bmod pm\), \(R=\lambda h_4\bmod pm\),
\(z=(\lambda s-o)\bmod m\). For all pairs with \(L+R=0\bmod p\)
form
\[
             x=\lfloor L/p\rfloor+\lceil R/p\rceil\bmod m .
\]
The upward rounding accounts for the carry when \(R\ne0\bmod p\),
so \(x=(L+R)/p\bmod m\). It suffices to cover all \(m\) outputs
\(x+z\). After scaling the sum in \(p^{21}\) units by \(\lambda\),
the only change is the translation \(o+216\lambda p^4 u\).

### Exact check of the translations

The [generator](generate_erdos404_depth19_middle.cpp) uses the
[centered list arithmetic](ERDOS_404_DEPTH18_UNIFORM.md#exact-enumeration)
with guard \(g_j\), high limb modulo \(p^8\), and the same 16 leaves
of alternating sizes 15 and 16. The unused slope is retained in
the packing. The three successive bounds on the absolute centered
low sum are
\[
 \lfloor g_j/14\rfloor,\quad
 \begin{cases}
  g_j\mathbin{\mathrm{div}}2^{31}&j=3,\\
  \lfloor7(g_j\mathbin{\mathrm{div}}2^{31})/8\rfloor&j=4,
 \end{cases}
 \quad
 \begin{cases}96\,000\,000&j=3,\\68\,000\,000\,000&j=4.\end{cases}
\]
The first join accounts for wrap, and the next two cannot wrap.
The second key including the radius offset fits 66 bits, leaving
62 bits for its mask. At the third join the code recovers the sums
from those masks. It checks all packed field sizes. In the product
recurrence the initial four products fit in the centered low limb
with zero high limb. Thereafter the negative multiplier has absolute
value at most 1023, so adding \(1024p^8\) before the high reduction
suffices. The factor times the low limb has magnitude below \(2^{108}\)
even with the offset for division. The two final lists in each
layer are matched at opposite low limbs. The generator writes
\(339h_j\bmod p^6\) in little-endian 64-bit words. Its final product
has magnitude below \(p^{14}<2^{128}\). The checker inverts 339,
checks the inverse and applies \(\lambda\).

| Layer | First half | Second half | Matched masks |
|---|---:|---:|---:|
| 3 | 240,390,539 | 240,258,139 | 300,823,584 |
| 4 | 579,526,684 | 579,390,344 | 2,470,015 |

In the [rolling bitmap check](verify_erdos404_depth19_translations.cpp)
take \(B=2^{35}\). Keep all \(L\)'s sorted by low digit and then by
quotient. The two half-open output intervals use different prefixes
of the same \(R\) file and different subsets of the 99 shifts.

| Output interval | Initial right masks | Source lookback | Shifts \(z\) below lookback | Uncovered |
|---|---:|---:|---:|---:|
| \([0,11B)\) | 250,000 | \(10B\) | 99 | 0 |
| \([11B,m)\) | 420,000 | \(6B\) | 61 | 0 |

For a requested source interval and a right mask, subtract
\(\lceil R/p\rceil\bmod m\) from the interval cyclically and look
up all quotients in the matching left list. Mark those pair sums.
Each worker owns a separate interval of \(2^{25}\) bits, except
for a possible partial last interval. If the lookback is \(H\),
generate sources starting \(H\) bits **before** the first output,
wrapping modulo \(m\). Keep a circular array of \(H+B\) bits.
When the current block has been marked, all sources needed for it
are present since \(0\le z<H\). For each shift read the bit string
starting \(z\) positions earlier, joining adjacent words across
unaligned and ring boundaries. Take the union. Only positions in
the requested output interval count. For any still absent output
check the remaining right masks directly by binary search for
\(x-z-\lceil R/p\rceil\bmod m\) in the appropriate list, now writing
\(x\) for the desired output. An unsuccessful repair stops the check.
All \(1,121,154,893,057\) positions are tested.

The first interval was checked as the first eleven output blocks
of the longer-lookback run, with 98,649,539,054 pair marks counted
with multiplicity and no repairs there. The second interval was
checked separately with the shorter lookback to reduce memory.
It counted 325,886,968,260 pair marks in the output interval. The
initial right list missed exactly one target, in block 11 counting
from zero including the six initialization blocks. A search of the
remaining right masks found a witness for it.
The replay ends the first run at the cut. The search uses list
filters throughout. The random-input hypotheses of
[the integer list-tree analysis, Theorem 1](https://arxiv.org/pdf/2410.06856#page=4)
are unnecessary for the finite check and give no deterministic
bound at growing depths.

## What the overlap can force at any depth

**Proposition (Sharp limit of a one-digit overlap).**
Let \(q_0=p^h\), \(h\ge1\). In \(\mathbb Z/(pq_0)\), let \(T\)
project onto every residue modulo \(q_0\) and \(S\) supply every
residue modulo \(p\). Then at least \(p-1\) labels modulo \(q_0\)
have two or more lifts in \(S+T\). The other labels can all be
singletons, with at most two lifts even on the exceptional labels.

Indeed thin \(T\) to one lift per label and \(S\) to one representative
per digit. Let \(X\) contain the unique outputs over singleton labels
for these thinned sets. If \(X\) is nonempty then \(X-S\subseteq T\),
since each \(s\) permits a matching coarse label. By
[Kneser's theorem, DeVos, Theorem 1](https://arxiv.org/pdf/1303.3539),
\(|X-S|\ge |X|+p-1\). For clarity, if the stabilizer has size \(l\),
it is proper and contained in the multiples of \(p\). Thus the \(p\)
translates of that subgroup by \(-S\) are disjoint, giving the
stronger bound \(|X|+(p-1)l\). Since \(|T|=q_0\), this proves the
claim. Enlarging the thinned sets cannot lose lifts. The intervals
\(S=[0,p)\), \(T=[0,q_0)\) give equality, with two lifts over just
\(0,\ldots,p-2\). For any prescribed label one can move these
exceptions away from it by translating \(T\).

At nineteen use \(q_0=p^4\), subtract a fixed earlier payment at
a 25-digit request and divide by \(p^{25}\). The selected set of
earlier witnesses gives \(S\) and the terminal witnesses give \(T\).
The interval example is consistent even with the *projected*
slope data in terminal units. At a fixed parameter \(v=N/p^{19}\)
one could assign the unrecorded next constant digit
\(a=-vB\bmod p\) to every retained point of slope \(B\), keeping
all the recorded data and making every resulting next digit zero.
This is an abstract obstruction to using the projections alone.
The actual constants are fixed by the factorials.

## Exact replay

For the walk result only the first Python command and the inherited
depth-eighteen cover are needed. For the translation computation use
64-bit little-endian Linux, CPython 3.12 and GCC 13 with OpenMP.
Allow about 50 GiB RAM and 3 GiB scratch space. Run from the root.

~~~bash
set -euo pipefail
src="$PWD/research/factorial"
python3 "$src/verify_erdos404_depth19_walks.py"
mkdir -p .scratch
d=$(mktemp -d "$PWD/.scratch/translation19.XXXXXX")
cd "$d"
python3 "$src/verify_erdos404_depth19_shifts.py" > shifts99
g++ -std=c++20 -Wall -Wextra -march=native -O3 -fopenmp "$src/generate_erdos404_depth19_middle.cpp" -o middle
g++ -std=c++20 -Wall -Wextra -march=native -O3 -fopenmp "$src/verify_erdos404_depth19_translations.cpp" -o check
export OMP_NUM_THREADS=10
./check
./middle 4
./middle 3
sha256sum scaled3 scaled4
./check 1
./check 2
~~~

The small controls check 120 circular reads, reject 120 deliberate
omissions and compare 27 joins and 8,397 repair queries to scalar
arithmetic. The expected digests are

~~~text
7f9bff2f4b912d8e5b11a2c1f814f852e6d5d95633d69e5cfb1b8ac694f92352  scaled3
a8a3bd5333a07699f712ae6c97b6ff9929fa70c2d3457ba11b2da8df6c73ee6e  scaled4
~~~
