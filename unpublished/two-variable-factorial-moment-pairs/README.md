# Consecutive factorial moments of the polynomials \((x+y)^D+c\,x(x+y)^{D-2}\)

[Review PDF](two-variable-factorial-moment-pairs.pdf) · [LaTeX source](main.tex) ·
[Metadata](metadata.json) · [Verification record](verification.json) ·
[Checksums](SHA256SUMS.txt)

Let \(\Lambda\) be the factorial functional in two variables,
\(\Lambda(x^iy^j)=i!\,j!\), and \(F=(x+y)^D+c\,x(x+y)^{D-2}\). The paper
proves that \(\Lambda(F^m)\) and \(\Lambda(F^{m+1})\) are not both zero, for
every integer \(D\ge2\), every \(c\) in a field of characteristic zero and
every order \(m\ge1\).

The central technique is the Laguerre matrix and the chord comparison. The
moment of order \(m\) is a constant times a polynomial \(P_m(c)\), and
\(c\,P_m(c)\) plus a constant is the characteristic polynomial of a complex
symmetric tridiagonal matrix. After scaling, the roots of \(P_m\) are the
solutions \(z\ne1\) of \(\det(z-A_m)=\det(1-A_m)\) with a matrix \(A_m\) of
small norm. A common root of \(P_m\) and \(P_{m+1}\) gives two such points on
one chord through the point 1, and the derivative of the logarithm of the
determinant along the chord excludes this.

- Sections 2 to 4: the matrix, the logarithm of its determinant, and the
  chord criterion. With exact traces of the first sixteen powers of the
  matrix it gives every integer \(24\le D\le99\) at the orders \(m\ge200\).
- Section 5: a cruder comparison with general bounds, for real \(D\ge63\)
  at the orders \(m\ge200\), and in two further ranges.
- Section 6: the orders \(m\le200\) for all nonzero integers \(D\) at once,
  by one prime for each order.
- Sections 7 and 8: the top degrees \(2\le D\le23\), by an arithmetic
  argument with primes that divide one of the integers \((D-1)m+2+j\).
- Section 9 describes the exact computations that the proofs use.

The mathematics is that of the research note
[The two-moment window for a flat top with a linear angular term](../../research/factorial/image-rigidity/FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md),
restricted to two variables and reordered. The note also holds results in
more variables and several observations that the paper leaves out.

## Build

Build the PDF from this directory with TeX Live 2023/Debian and latexmk 4.83.

~~~sh
SOURCE_DATE_EPOCH=1798156800 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=two-variable-factorial-moment-pairs main.tex
~~~

## Supplement

The supplement is kept next to the research note and is not copied here.
[SHA256SUMS.txt](SHA256SUMS.txt) pins these files, the research note and
the manuscript.

- [flat_top_linear_angular_two_window.gp](../../research/factorial/image-rigidity/flat_top_linear_angular_two_window.gp):
  the PARI/GP program of Section 9, with its output
  [flat_top_linear_angular_two_window.txt](../../research/factorial/image-rigidity/flat_top_linear_angular_two_window.txt).
  The paper uses its parts T2, T6, T8, S4, P4, B2, D1, E1, F1, G1, M2, L4
  and N2. The program has further parts, for more variables and for
  statements that the paper does not contain.
- [flat_top_linear_angular_two_window_chord_second.gp](../../research/factorial/image-rigidity/flat_top_linear_angular_two_window_chord_second.gp)
  with [its output](../../research/factorial/image-rigidity/flat_top_linear_angular_two_window_chord_second.txt):
  a second implementation of the certificate for \(24\le D\le99\).
- [flat_top_linear_angular_two_window_chord_second.py](../../research/factorial/image-rigidity/flat_top_linear_angular_two_window_chord_second.py)
  with [its output](../../research/factorial/image-rigidity/flat_top_linear_angular_two_window_chord_second_py.txt):
  the certificate at five top degrees in Python.
- [flat_top_linear_angular_two_window_circles_second.py](../../research/factorial/image-rigidity/flat_top_linear_angular_two_window_circles_second.py)
  with [its output](../../research/factorial/image-rigidity/flat_top_linear_angular_two_window_circles_second.txt):
  a second implementation of the bounds for the number \(X\) of Section 5.

Run them from the directory of the research note, with PARI/GP 2.15.4 and
Python 3. The first command takes about a quarter of an hour.

~~~sh
gp -q -s 3000000000 flat_top_linear_angular_two_window.gp
gp -q -s 2000000000 flat_top_linear_angular_two_window_chord_second.gp
python3 -I flat_top_linear_angular_two_window_chord_second.py
python3 -I flat_top_linear_angular_two_window_circles_second.py
~~~

Check the pinned files from this directory.

~~~sh
sha256sum -c SHA256SUMS.txt
~~~

## Review status

The proofs and the computations were checked inside this project only. The
second implementations were written by separate agents of this project that
did not read the main program or its output. They are not independent
replays. There is no second implementation of the computations for the
orders up to 200 or for the top degrees up to 23. No external review, no
independent replay and no formal verification has taken place. An AI agent
of this project read the first edition from the PDF alone. It found no
error in a proof and eight errors in remarks, which the present edition
corrects. This is internal review. The
[verification record](verification.json) says what was checked, what that
reader answered and what was revised.
