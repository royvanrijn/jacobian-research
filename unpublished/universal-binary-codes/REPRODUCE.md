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
  classes. The two Hilbert ranks are six and five. The five explicit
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

Failure of a required identity, assertion or GP check stops the replay.
A successful run ends with the line about 300 direct pair counts and
256 six-vertex determinants. Finite checks do not establish the
unrestricted valuation formula or the density theorem.
