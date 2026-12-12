# All-index coprimality and nonvanishing for elliptic factorial moments

[Review PDF](elliptic-factorial-moments.pdf) · [LaTeX source](main.tex) ·
[Metadata](metadata.json) · [Verification record](verification.json) ·
[Checksums](SHA256SUMS.txt)

The paper computes the exact dyadic valuation of the padded resultant of
the original elliptic recurrence at every index. Retaining the vertical
edge gives a direct proof of transcendence of the triangle periods at
nonzero algebraic scales. The resulting eventual nonvanishing covers all
complex scales in the ordinary elliptic family with any fixed monomial
multiplier, its stated Gamma version,
and independent elliptic phases on the prescribed block-radial families.
The widened dyadic condition on the cubic shape parameter can be dropped
at even transverse marker degree. For real algebraic \(A>0,\ c>1/4\) and
nonzero algebraic \(\xi\), the marked triangles jointly generate a polynomial
ring over all compact polynomial affine-line periods. The two interior
generators for each distinct triple are independent even at mixed
critical-value collisions. This assertion has no dyadic hypothesis.

Section 7 treats \(X-X^d/d+AY^r\) for \(d\ge3\), even \(2\le r\le d\),
and real algebraic \(A>1\). There are \((d-1)r/2\) independent interior
values per tuple over the compact polynomial line field. When \(d,A,\xi\)
are fixed, distinct \(2\)-adic valuations of \(r\) suffice. Section 8
separates all even powers for one common \(d,A,\xi\) through degree nine,
and outside a finite set of \(A\) in each higher degree. The marked nonvanishing and factorial results require
\(d-r+v(rA)>1\) at some normalized place over two, always true for
\(A=2\). The extension includes degenerate transverse critical points.

Section 9 removes the coefficient exceptions for \(-1<v(A)\le1\)
at a normalized place over two. If \(v(A)>-1\), it also gives a
sufficient degree bound for each fixed coefficient. Different degrees
can be combined freely within the theorems. For distinct triples
of equal degree the left endpoint rate of each must differ from
both endpoint rates of the others. In particular at \(A=2\) and
one nonzero algebraic scale the presentation covers all degrees
and powers jointly. This concerns compact triangles and line periods.

Section 10 adjoins the unit-cube integrals with phase
\(\lambda x_1\cdots x_n\) for every \(n\ge2\) and nonzero algebraic
\(\lambda\). They are jointly independent over the field of all the
line and triangle values in the paper. Polynomial marks reduce to these
generators and faces. The square at \(-1\) gives the sum of Euler's
constant and the exponential integral at one.

Section 10.1 reduces mixed multiplicative differences of noncompact
integrals to compact boxes. For example, the values
\(E_1(4x)-2E_1(2x)+E_1(x)\) at distinct positive algebraic \(x\)
are independent over the same base. The bound for unmodified values
allows exceptions.

Build the PDF from this directory with TeX Live 2023/Debian and latexmk 4.83.

~~~sh
SOURCE_DATE_EPOCH=1797033600 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=elliptic-factorial-moments main.tex
~~~

The exact checks use Python 3.13.5 and SymPy 1.14.0 with assertions enabled.
Their deterministic inputs are defined in the scripts.

~~~sh
python check_elliptic_coprimality.py
python check_vertical_edge.py
python check_infinity.py
python check_slope_separation.py
sha256sum -c SHA256SUMS.txt
~~~

The replay outputs are [coprimality-checks.txt](coprimality-checks.txt) and
[vertical-edge-checks.txt](vertical-edge-checks.txt). The proof in
[main.tex](main.tex) establishes the all-index statements. The first two scripts supply bounded regression checks.
The last two supply exact sign and polynomial gcd certificates used in
Section 8 for degrees six through nine. Their concatenated output is
[slope-checks.txt](slope-checks.txt). Independent mathematical review and
PDF-only blind-reader review remain pending.
