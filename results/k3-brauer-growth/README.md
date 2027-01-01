# Exact growth of Brauer invariants of a fixed K3 surface

[Read the paper](k3-brauer-growth.pdf) · [LaTeX source](main.tex) · [Edition and review record](metadata.json)

**Roy van Rijn** · [Hexagon preprint v1](https://hexagonmath.org/2612.12599v1) · 30 December 2026 · [Deposited files](published/)

This paper studies one fixed projective K3 surface over a number field.
Theorem 1.1 gives the leading constant for the largest group of geometric
Brauer classes fixed over an extension of degree at most \(D\).
Theorem 1.2 gives the leading constant for the arithmetic
transcendental quotient. Both maxima have the same exponents. The
constants can differ, as the Fermat quartic over \(\mathbb Q(\mu_8)\)
shows. There the arithmetic maximum equals the geometric maximum
divided by 64 at every degree budget.

## Scope and proof

The [research proof](../../research/arithmetic/K3_BRAUER_GROWTH.md)
is the source for this article. Sections 3 and 4 identify the subspaces
of least stabilizer cost and compute the finite group contributions.
Section 5 uses absolute Hodge classes on powers of a K3 surface to
control all local determinants at once. Section 6 gives the leading
constant in (15) and shows that every maximizing extension for
sufficiently large \(D\) contains \(K^0\).

Section 7 proves the arithmetic equivalent. Formula (16) divides out the
gains at all good primes in the starting subgroup's support. Coprime
orders multiply, and any overlap of the two fields only reduces the
degree cost. Formula (18) replaces the field supremum by an attained
maximum on invariant lifts at the exceptional primes. The proof gives
no general bound on the depths required. Formula (19) evaluates both
constants for the Fermat quartic.

Corollary 8.1 assumes bounds on the geometric Néron–Severi discriminant
and the joint adelic index. The further deduction for bounded ground-field
degree uses separate [discriminant](../../research/arithmetic/UNIFORM_K3_BRAUER.md)
and [image](../../research/arithmetic/K3_UNIFORM_IMAGE.md) results.
[Simultaneous growth](../../research/arithmetic/K3_SIMULTANEOUS_BRAUER_GROWTH.md)
concerns several surfaces over a common extension. Neither extension of
scope enters this paper.

## Build and review

Run in this directory with TeX Live 2023 and latexmk 4.83.
The bibliography is included in the source.

```sh
SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=k3-brauer-growth -interaction=nonstopmode -halt-on-error main.tex
```

A clean build reproduced all 14 pages byte for byte. The metadata
records the source checks, internal reading and visual inspection.
The reader had general repository instructions, so a fully isolated
PDF reading remains open. Independent mathematical review should focus
on Lemmas 3.1, 5.1 and 5.2 and both bounds in Proposition 6.2,
then on the lift criterion (17), attainment and the joint Galois image
in the Fermat example.
