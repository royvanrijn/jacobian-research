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
are fixed, simultaneous tuples require distinct \(2\)-adic valuations
of \(r\). The marked nonvanishing and factorial results require
\(d-r+v(rA)>1\) at some normalized place over two, always true for
\(A=2\). The extension includes degenerate transverse critical points.

Build the PDF from this directory with TeX Live 2023/Debian and latexmk 4.83.

~~~sh
SOURCE_DATE_EPOCH=1797033600 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=elliptic-factorial-moments main.tex
~~~

The exact checks use Python 3.13.5 and SymPy 1.14.0 with assertions enabled.
Their deterministic inputs are defined in the scripts.

~~~sh
python check_elliptic_coprimality.py
python check_vertical_edge.py
sha256sum -c SHA256SUMS.txt
~~~

The replay outputs are [coprimality-checks.txt](coprimality-checks.txt) and
[vertical-edge-checks.txt](vertical-edge-checks.txt). The proof in
[main.tex](main.tex) establishes the all-index statements. The scripts
supply bounded regression checks. Independent mathematical review and
PDF-only blind-reader review remain pending.
