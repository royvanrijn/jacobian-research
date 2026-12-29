# Build and verification for K3 point counts

[Paper](k3-multiplicity-one.pdf) · [Overview](README.md) · [Review record](metadata.json) · [Checksums](SHA256SUMS.txt)

## Reproduce the paper

Run the build command here or in a clean extraction of the ZIP with
TeX Live 2023 (Debian) and latexmk 4.83. Run the checksum command in
this directory, which contains the complete local package.

```sh
SOURCE_DATE_EPOCH=1798416000 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=k3-multiplicity-one main.tex
sha256sum -c SHA256SUMS.txt
```

The source includes the bibliography. The written proof uses no computational premise.

## Check the example in Section 5.1

This optional Python 3.12 calculation counts affine solutions on each finite fibre, adds the zero section and uses the last constant in the list for the fibre at infinity.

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

The three cases cover a nonsplit prime, a split prime where the sign changes and a split prime with trivial sign. The calculation illustrates the congruence at these primes. The density follows from the proof in the paper.

## Review scope

The [research note](../../research/arithmetic/K3_MULTIPLICITY_ONE.md#review-scope) lists the comparisons and the equality criterion awaiting independent specialist review. The criterion applies to given surfaces. It provides neither a period algorithm nor a list of models.

The [Hexagon record](HEXAGON.txt) and [structured fields](hexagon-metadata.json) preserve the local submission materials. The checksums cover the local files. The public edition remains pending.
