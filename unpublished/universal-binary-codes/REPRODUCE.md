# Universal Binary Codes in One Modular Form

The LaTeX source contains its bibliography. Run the following in the
directory containing main.tex, symbols.gp and verify.py.

~~~sh
SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
sage -python verify.py
~~~

The build uses TeX Live 2023/Debian, pdfTeX 1.40.25 and latexmk 4.83.
The replay uses SageMath 10.9 and a separate PARI/GP 2.15.4 executable
named gp on PATH. It invokes GP with startup files disabled and a 512 MB
stack. Keep Python assertions enabled. No database of elliptic curves,
online service, precomputed ideal table or other project files are needed.

## Expected results

* GP checks the minimal model, residual cubic and splitting, signed
  modular symbols on 432 paths, and differences −6, −1, −8, −1.
  It certifies the degree-twelve field's class group and the dyadic
  classes. In the cubic field it verifies the three dyadic generators,
  inertness at 3 and 5, and the norm of the balancing unit. The two
  Hilbert ranks are six and five. The five explicit
  elements give the exact invertible matrix in Appendix A.
* The Sage script constructs the quaternion order and enumerates right
  ideals until the computed mass reaches 430/12 at 37 classes.
  A unimodular basis change shortens the search. Exact Gram bounds
  and rational completion of squares determine all short vector
  counts. The two Hecke cuts have dimensions two and one.
* For n equal to 3, 91, 119, 259, 511, 623, 663, 1443 and 2847, the
  modular-symbol ratios and squared ternary counts both give
  1, 0, 4, 4, 0, 36, 4, 4 and 0, respectively. The signed value
  at 3 is one. The twelve signed coefficients in Section 1 are
  asserted individually.
* The small graphs give the constant-size rows for dimensions one
  through three. For dimension four the script counts all 300 pair
  coefficients on the 25 primes, computes 256 six-vertex determinants
  and checks that the seven Hamming readings give the weight counts
  1, 7, 7, 1 at weights 0, 3, 4, 7. The passage from determinants
  to large-index coefficients uses Theorem 2.1. The checks do not
  enumerate the lattice points for all six-factor indices.
* The two examples in Section 7.2 use 27 direct counts. In pair order
  12, 13, 14, 23, 24, 34 the six larger coefficients in the first
  example are 4, 8, −52, −60, 4 and −4. The example with moving edge
  7, 47 gives 16. The checker verifies the table by block nullities.
  Identification with 2-Selmer dimensions uses Section 6.
* The checker also runs through all 64 binary matrices of size 2 by 3
  and all eight alternating blocks on three moving vertices. Across
  all row and column subsets it compares 16,384 block ranks and 5,120
  square determinants, including empty matrices. Odd sizes here test
  linear algebra only, without invoking a twist of odd support.
* For Proposition 4.3 the script spans each of the 1,023 hyperplanes
  using the 29 columns in the paper. It evaluates the length-32
  polynomial on both endpoints and all eleven possible interior
  weights. At lengths 29 and 35 it uses the allowed even weights.
  At lengths 28 and 34 it also imposes complement symmetry. Each
  displayed weight identity is checked by exact rational row reduction
  modulo the constraints on the first three dual counts.
* The final check takes the seventeen lower and upper endpoints in
  Chubenko and Kurz and the seventeen ordinary distance upper bounds
  recorded in LITERATURE.md. It applies the distance test and the
  length-41 exclusion after extension or shortening. The replay uses
  these external inputs offline. It does not reproduce the external
  classifications.

Failure of a required identity, assertion or GP check stops the replay.
A successful run ends with the lower bounds
`[1, 3, 6, 9, 13, 15, 20, 24, 26, 29, 32, 35, 40, 42, 45, 47, 52]`.
Finite checks do not establish the unrestricted valuation formula
or the density theorem.

## Joint costs in Theorem 4.4 and Appendix C

Run in the extracted archive with assertions enabled. These commands
use Python 3.10 or later, SageMath as above and g++ (tested with 13.3.0).

~~~sh
python3 pools.py --binary
g++ -std=c++17 -Wall -Wextra -O3 joint.cpp -o joint
./joint
sage -python pools.py
~~~

The first command checks the abstract graphs, all 32,768 assignments
of active vertices on the Chubenko–Kurz generator in dimension six,
and the ten rows of Section 4 in table order. There are 4,128 readings,
including each zero. The respective maxima are 8, 10, 10, 12, 12, 14,
14, 16, 16 and 18. Rows 2, 6, 9 and 10 use variable counts.

The C++ program uses no input file. For the two weight-three differences
it finds six balanced choices for one four-point group, each with a unit
difference. The other four group tests give 153, 610, 88 and 30 choices.
The two orbit covers have 49 and 693 labelled multisets. Compare each
of the five rows with Appendix C.3. The final pairwise counts are
20, 91, 423532, 1758198 and 1255321. No triple passes the last tests.
The expected final line is `All three-line exclusions passed`.

The final command repeats the pool checks using the actual primes.
It compiles `counts.cpp` in a temporary directory. This is the exact
ternary counter from
`research/arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp`,
also located automatically when running in the checkout. Allow several
minutes. Sage constructs the forms and checks primality and residues.
The counter evaluates 1,642 distinct coefficients through index
217188285879, covering active pairs and active-to-helper pairs.
For each helper the sum of neighbouring active columns must equal
its label. The kernel checks set the unused edges between helpers to
zero. Lemma 4.5 permits every choice of those edges. As for dimension
four, the passage to the large indices uses Theorem 2.1.

To encode a generator column, regard its first entry as bit zero and
pad higher entries with zeros to the pool dimension. For example,

~~~python
from pools import POOLS, reading
fixed = reading(POOLS[0], 7)
~~~

This gives the seven fixed primes for the sum of the first three bits
in dimension five. Multiply by the same admissible moving prime in
each coordinate and use equation (1) with the actual factor count.

## Nonlinear readings

Run `python3 nonlinear.py` with assertions enabled (standard library,
tested with Python 3.12.3). The constructor takes an integer truth table
whose bit at position x is the value at input x. The low k bits of each
returned entry give its linear coefficients and bit k gives its constant.
Thus the matrix can be imposed entry by entry on the cross adjacencies
using the designated inputs of Corollary 7.5. For example, the following
table represents the conjunction of two bits.

~~~python
from nonlinear import affine_matrix, evaluate

matrix = affine_matrix(2, 0b1000)
assert [evaluate(2, matrix, x) for x in range(4)] == [0, 0, 0, 1]
~~~

The default split follows Section 7.5, with t set to zero for k below
four. It need not give the smallest matrix for a particular function.
The checker exhausts k from zero through three with that split. The
following explicit splits exercise the nonlinear terms at small sizes.
It computes each determinant by binary elimination on every input.

| (a, b, t) | Order | Tables | Comparisons |
|---|---:|---:|---:|
| (1, 1, 2) | 4 | 65,536 | 1,048,576 |
| (1, 2, 2) | 6 | 130 | 4,160 |
| (4, 1, 3) | 40 | 354 | 90,624 |
| (4, 2, 3) | 42 | 610 | 312,320 |

The first row exhausts four-bit functions. Each later row uses the
two constants, every point indicator and 96 tables from Python's
`Random(431).getrandbits(2**k)`, restarting the generator per row.
For each split the program also checks that replacing union by symmetric
difference in the repeated-variable example changes the determinant at
zero. These tests cover the binary construction. They do not sample
primes, check densities or prove the asymptotic bounds.

## Next bit

Run `python3 second.py` with Python 3.10 or later. The program uses
all the nonzero columns as a blocking set. It builds each selected
graph, tests its kernel, then evaluates the plane wedges on every
alternating form on the kernel of the row. The total numbers of
row and form pairs are 184, 3,008 and 97,280 for dimensions 2, 3
and 4. Each row has equal weight despite different numbers of forms.
Of the 455 triples of distinct three-spaces in four dimensions,
420 have one compatible row out of sixteen and 35 have twelve.
This tests finite linear algebra. The choice of primes and the
identification of the second bit with a pairing use Section 8.

## Gray readings

Run these commands in the extracted archive with Python assertions enabled.
The second command includes the first and uses the same SageMath and C++
tools as the joint pool checks. Omit the CSV option to check without
creating a table. The output path must be new.

~~~sh
python3 gray.py --binary
sage -python gray.py --csv nordstrom-robinson.csv
~~~

The binary checks put the octacode in systematic form by row operations
modulo four. For each of the 256 messages they compare the eight systematic
entries and eight order-two determinants with direct Gray conversion, for
both values of the last cell in both arrays. Each affine space has dimension
nine. The word span has dimension eleven, the minimum pairwise distance is
six and the weight counts are 1, 112, 30, 112, 1 at weights 0, 6, 8, 10, 16.
The distance polynomial is checked at all seventeen arguments.

For every message and generator column with zero through four symbols,
69,905 pairs in all, the two bordered determinants and the selected
path minors give the bits of the inner product modulo four. The checker
verifies the rank, the plane conditions and both lists of spare incidences
through dimension ten. It lifts the bases for dimensions 3, 5, 7 and 9
using a check matrix with entries zero and one.

For a separate length-64 test, the coefficients in increasing order of
the polynomial after (51) of Hammons et al. are 11120122010303133013212213.
The six shifted rows with a zero-sum column give the quaternary Kerdock
code. The checker compares all 4,096 words with the bordered readings
and obtains minimum Lee weight 28. After row reduction every column
has odd weight modulo two, with maximum five. On the dual side, lift
the 26 plane rows by correcting the six pivot entries by even amounts.
The maximum number of odd entries in a column is four. Thus order
three suffices for both codes.

For that dual, 2,081 distinct syndromes account for all errors of Lee
weight at most two, by the Gray isometry. Two words at distance at most
four would have intersecting balls of radius two. Every dual word has
even Lee weight since the sum of the binary check rows is all ones.
The radius-three ball exceeds the 4,096 syndromes, forcing distance six.

### Prime witnesses

The arithmetic replay reconstructs the ternary forms with verify.py
and compiles counts.cpp in a temporary directory. In each array it
sets the spare cell to zero, groups moving primes by their computed
columns and uses the first unused representative, in column order.
The three rows of this table are separate constructions.

| Fixed primes in order | Moving primes per word | Largest moving prime | Pair checks | Distinct five-factor indices counted directly |
| --- | ---: | ---: | ---: | ---: |
| 17, 313, 233 | 8 | 947 | 126 | 124 |
| 13, 181, 241, 401, 557, 577 | 4 | 9187 | 1683 | 8 |
| 13, 241, 401, 557, 577, 853, 1249, 1553 | 3 | 47287 | 9764 | 8 |

Every row checks all 256 tuples by exact pair coefficients and minors.
Pair checks include the fixed pairs with index three times their product.
The first row also counts **every output coefficient** directly, through
index 842096139. There are 4,096 readings with repetitions. The other
two rows directly count the full word for messages (1,0,1,0) and
(2,2,1,2), respectively, and use Theorem 7.1 for the remaining
five-factor readings. The six-fixed-prime example checks all sixteen
signed integers printed in Section 7.6.

The CSV gives one row per message. Fields contain space-separated
integers in the paper's order. It includes all three moving tuples,
and for the three-fixed-prime construction also the fixed tuple, all
sixteen indices and their signed coefficients. Divide the first eight
by two and the last eight by four before reducing modulo two. This
table witnesses existence. The limiting uniform law follows from the
proof with the spare entry left free.

## Groups of twists

The standard arithmetic replay includes the tests for Section 7.8.
To export the table of 4,096 readings, give a new file name.

~~~sh
sage -python gray.py --groups-csv groups.csv
~~~

The binary pass verifies that deleting the designated row and column
leaves determinant one, that toggling the cell complements the bit,
and that no other reading uses that cell. For every message and both
values of the spare entry it computes graph nullities with each possible
moving block on the chosen one or two columns.

For the six by four example it checks that the eleventh index is
77,797,239 with cross rows 11 and 00 and signed coefficient −32.
PARI/GP with effort zero gives first three ellrank components 0, 2, 0.
The descent alone leaves the rank undetermined. The length formula
gives rank zero and two cyclic factors of order eight.

For the extra table with fixed primes 13, 73, 137, use the three by
eight transpose, set the spare entry to zero and process the columns
in order. Take the smallest unused representative of the required
column with the following extra tests.

* For columns two through five require both five-factor coefficients
  involving column one and the current column to be nonzero modulo 16.
* For columns six through eight require all three two-factor coefficients
  to be nonzero modulo eight, including the spare position.

The replay counts 510 pair coefficients and 316 five-factor coefficients
including rejections. The selected words use 190 distinct indices through
5,315,221,743. All have valuation equal to the minor order on a one and
one greater on a zero. The CSV lists the negative discriminant, signed
coefficient, dimension, rank and cyclic orders of the two-primary group
at each coordinate. A separate GP descent on those 190 twists returns
the first three components 0, 0, 0 and 0, 0, 2 exactly 95 times each.
These witnesses involve extra selection. They do not sample a density.

The supplementary function pure_grid also checks 25 coefficients
through index 72,325,227 on fixed primes 89 and 13. It checks all eight
possibilities for the two by two matrix with rows (1,x) and (y,z).
The absolute coefficient is four or eight according as the determinant
is one or zero. The program makes no claim about odd-primary groups.
