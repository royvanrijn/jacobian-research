# Sharp multiplicity one for K3 point counts modulo p

[PDF](k3-multiplicity-one.pdf) · [LaTeX](main.tex) · [Metadata and review](metadata.json) · [Research note](../../research/arithmetic/K3_MULTIPLICITY_ONE.md)

This draft computes the full agreement density. Theorem 2 gives the two
formulas. Theorem 1 characterizes the maximum for nonisomorphic
transcendental representations by a period ratio. Section 5 exhibits both
a rational quadratic twist and an example where the character over the
common endomorphism field cannot descend to a quadratic character over
the rationals.

## Hexagon submission

[Source ZIP](k3-multiplicity-one-hexagon-source.zip) · [Copy-ready form](HEXAGON.txt) · [Structured fields](hexagon-metadata.json) · [Deposit terms](https://hexagonmath.org/about)

The package is prepared locally. Only the ZIP goes in the source field on
[Hexagon](https://hexagonmath.org/submit). Its sole member is the pdfLaTeX
entry point `main.tex`. The form uses standard TeX in place of the paper’s
local macros. Confirm the contributor details, AI disclosures, extent of
human understanding, license and declarations before depositing. Compare
the processed abstract and PDF with the local edition. No submission has
been made. The [specialist review](../../research/arithmetic/K3_MULTIPLICITY_ONE.md#review-scope)
remains open.

## Build and verification

Run the build command here or in a clean extraction of the ZIP with
TeX Live 2023 (Debian) and latexmk 4.83. Run the checksum command in
this directory, which contains the complete local package.

```sh
SOURCE_DATE_EPOCH=1798416000 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=k3-multiplicity-one main.tex
sha256sum -c SHA256SUMS.txt
```

The bibliography is in the source. No computation is required for the
proof. For an optional exact check of the order-66 example, the following
Python 3.12 code counts affine solutions on every fibre, adding the zero
section and using the last constant for the fibre at infinity.

```python
from math import comb

def count(p, a):
    roots = [0] * p
    for y in range(p):
        roots[a*y*y % p] += 1
    constants = [t**12 + t for t in range(p)] + [1]
    return p + 1 + sum(roots[(x**3 - c) % p]
                       for c in constants for x in range(p))

for p, expected in [(5, (36, 36)), (67, (4311, 4937)), (199, (39785, 39785))]:
    pair = count(p, 1), count(p, 2)
    assert pair == expected
    diff = 0
    if p % 66 == 1:
        q = (p-1)//66
        diff = (-1)**(11*q) * comb(33*q, 22*q) * comb(11*q, 5*q)
    for a, n in zip((1, 2), pair):
        assert (n-1-diff*pow(a, (p-1)//2, p)) % p == 0
    print(p, pair, tuple(n % p for n in pair))
```

The three cases cover a nonsplit prime, a split prime where the sign
changes, and a split prime with trivial sign. Independent specialist
review of the comparisons and the equality criterion remains open.
The period criterion concerns pairs of given surfaces. It supplies
neither an effective period algorithm nor a list of models.
