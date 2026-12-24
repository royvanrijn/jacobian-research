# Hecke Algebras and Arithmetic at 2

Computations for the five volumes by Roy van Rijn.
The exact research revision and source directory are in SOURCE.txt.
The [Zenodo edition](https://zenodo.org/records/25601687) preserves the original archive.
This package accompanies the current revision of the book.

## Quick start

Extract the archive into a fresh directory, enter the folder containing
this README and run the following commands in a Linux shell. The first
checks file integrity. The next two use Python 3 and PARI/GP.

~~~sh
sha256sum -c SHA256SUMS
python3 replay/check_selmer_line.py
python3 replay/check_squarefree_four.py
~~~

For a calculation on the stored algebras at 4481 and 11321 with Python
alone, run the following command.

~~~sh
python3 replay/check_opening_operators.py
~~~

Use COMMANDS.md in the extracted archive to choose further checks. The standalone
[computational index](computations-index.pdf) maps levels to scripts and stored inputs. Run commands from
this directory. Keep an untouched copy if regenerating data. Some scripts
write tables or compile local helper programs. Allow separate scratch
directories for the shell drivers.

### Cotangent directions and determinants

Run the following checks from the extracted archive.

~~~sh
python3 replay/check_genus_splitting.py
python3 replay/check_cotangent_rows.py
gp -fq -s 256M < replay/check_cotangent_rows.gp
python3 replay/check_hecke_witt.py
~~~

The first program enumerates the binary slice ranks in the example
where the rational maximum rises from 4 to 9. The next two programs
come from the Python and GP blocks of HECKE_COTANGENT_DIRECTIONS.md
at the recorded revision, with data paths relative to this directory.
The Python assertions compare the total sign on 416 classes in 23
stored fields, the linear possibilities once a map modulo four exists,
and the row test on 140 prime-level tables. They compare multisets
within each level. The GP program checks field hypotheses, including
the two possible values of the last field bit. It does not construct
Hecke maps. The final program tests the Witt projection and the
regular determinants for the square above 67.

For the comparison with the cubic Selmer prediction on all 153
decoded tables, run `python3 check_arithmetic_fingerprints.py` without
the write option. At 28279 this compares multisets, with no choice
of a bijection between the four fields and tables. This replay
reads the stored field list and does not certify its completeness.

## Environment

The recorded research environment includes Python 3.12, PARI/GP 2.15.4
and SageMath 10.9. Sage commands use its Python interpreter. Some checks
also require Singular, NumPy, python-flint, Pillow, or a C++17 compiler with
OpenMP. The
Brandt routines use Sage's M4RI. Individual scripts document extra options
and resource needs. The five-twist check uses python-flint 0.9.0. The full symbol calculations can require 16 GiB or
more. The archive includes code, input data and a reference index.

## Additional computations

For the three lattices in Volume II, use the integral transfer and component checks before the directed isogeny calculation. The last uses NumPy, Sage on PATH and a C++ compiler. Its optional directory argument must designate an empty directory.

In Volume IV the graph, pairing and cube tests check finite configurations, moment identities and sample counts. The individual prime law and the saving of one prime use the stated short character sum hypothesis. In Volume V the equal-four, multiplicity and paired-prime tests cover finite modules and graphs. Prime selection and the infinite towers require the arguments in the text.

## Scope of the checks

Field tests supply finite inputs to proofs. Symbol calculations construct
Hecke actions. Stored-table checks verify algebraic properties of the
specified tables. The logical implications are in the papers.

The Kilford–Wiese data include parsed records and 153 decoded multiplication
tables. The profile survey covers 142 tables of length at most 26. The
original source archive is absent. Independent confirmation of the original
encoding and modular origin of every table remains open. See Volume I, paper 3, for
the exact qualifications and references.

The table decoder has two portable path changes. From this directory,
the following commands reproduce all 153 tables and compare the result
with the copy in data/. The default limit of 4000 skips three records.

~~~sh
python3 src/decode2.py lexdesc 6000
cmp decoded_gf2_lexdesc.json data/decoded_gf2_lexdesc.json
~~~

The two Kummer surface programs at the end of COMMANDS.md use PARI/GP.
The quartic file is the GP block of HECKE_KUMMER_VARIETIES.md and the
local and residue tests are the two consecutive blocks of
HECKE_KUMMER_NORMS.md in research/arithmetic at the recorded revision.
The latter must run in one session. PARI's ellrank comparison concerns
the marked plane. At 1969 the ambient space has extra dimensions.
The remaining programs and input files are taken directly from that revision.
The checksums cover every file except SHA256SUMS itself.
