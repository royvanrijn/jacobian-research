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
