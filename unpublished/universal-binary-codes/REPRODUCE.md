# Universal Binary Codes in One Modular Form

The LaTeX source contains its bibliography. Run the following in the
directory containing main.tex, symbols.gp and verify.py.

~~~sh
SOURCE_DATE_EPOCH=1798502400 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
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
* The two examples in Section 7 use 27 direct counts. In pair order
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
