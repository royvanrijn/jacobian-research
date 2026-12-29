# Hecke Algebras and Arithmetic at 2. Volume IV. Randomness and Extremes in Arithmetic Families

[Read Volume IV](volume-iv.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Two twisting primes agree at the first pairing. At the second, the same plane survives for one and disappears for the other. How often can an entire subspace survive? Chapters 1–6 construct the pairings, Chapters 7–11 study how their labels vary and Chapters 12–15 count the surviving subspaces and exact groups.

For the 16-Selmer threshold and its Poisson law, read Chapters 4–6 and 11–13. Chapter 14 studies exact groups of type (8,8). The individual prime law and the one-prime saving in Chapters 8–9 use a short character sum hypothesis. Volume III supplies the graph construction. Chapter 5 proves the general calculation with two relaxed primes before overlapping supports are introduced.

## Contents

- [Introduction](introduction.tex)
- [1. Arithmetic graphs and Selmer kernels](kernels.tex)
- [2. Simultaneous Cassels–Tate pairings](pairings.tex)
- [3. Prescribing higher primary groups](prescription.tex)
  - [Graphs on marked Tate–Shafarevich groups](marked-graphs.tex)
- [4. Second pairings and shared Selmer planes](prime-pairings.tex)
  - [Higher pairings on shared Selmer planes](shared-planes.tex)
- [5. Higher reciprocity on cubes](cubes.tex)
  - [Reading two relaxed primes at arbitrary precision](relaxed.tex)
- [6. Reciprocity with overlapping prime supports](overlap.tex)
- [7. Growing Selmer graphs](growing.tex)
  - [The twenty-ninth twist](growing.tex) gives a six-dimensional example of [partial survival](../../../research/arithmetic/HECKE_PAIRING_FIELDS.md#what-the-other-36-twists-tell-us).
- [8. Prime twists and octic spins](spin.tex)
- [9. Saving a twisting prime](saving.tex)
- [10. Hidden arithmetic in randomly labelled graphs](hidden.tex)
- [11. Changing the origin of a Selmer pairing](origin.tex)
  - [Choosing a mark after observing a row](fixed-marks.tex)
- [12. The largest surviving Selmer subspaces](extremes.tex)
- [13. The 16-Selmer threshold and its Poisson law](sixteen.tex)
  - [The first dependent space and the critical count](critical.tex)
- [14. Counting exact primary groups in a cube](counting.tex)
  - [Two marked primes on the same cube](two-marks.tex)
- [15. Every lifting history at fixed height](histories.tex)
- [P14 · Theorem H and the limits of prime labels](P14.tex)

For fixed directions and a moving common twist, [Theorem 7.4](growing.tex) gives the full-trace test, the polynomial law including partial survival and the minimum Galois degree for the highest coefficients. For the two marks 19417 and 2393 in Chapter 14, on survival and with at least three moving primes, the sum is the only information a fixed field can recover about the four third bits. The field needs degree at least 3,145,728. In (T4) the waiting times after simultaneous survival to height d+1 have independent geometric limits on every fixed d-dimensional cube satisfying the test.

## Proof sources

- [Marked isometries and graph completions](../../../research/arithmetic/HECKE_GRAPH_REALISATION.md)
- [Every fixed height](../../../research/arithmetic/HECKE_LIFTING_UNIVERSALITY.md)

- [Prime-level depth from the cubic field](../../../research/arithmetic/HECKE_PRIME_DEPTH.md)
- [Minimum Galois degrees for pairing differences and translated cubes](../../../research/arithmetic/HECKE_PAIRING_FIELDS.md)
- [Second Cassels–Tate pairings on primes and their products](../../../research/arithmetic/HECKE_PRIME_PAIRING.md)
- [Shared Selmer planes at higher lifting steps](../../../research/arithmetic/HECKE_SHARED_PLANES.md)
- [Higher reciprocity on a cube of quadratic twists](../../../research/arithmetic/HECKE_PAIRING_CUBES.md)
- [Selmer graphs and surviving cubes in growing dimension](../../../research/arithmetic/HECKE_GROWING_PAIRINGS.md)
- [The individual second pairing as a spin](../../../research/arithmetic/HECKE_PRIME_SPIN.md)
- [Saving a twisting prime in higher descent](../../../research/arithmetic/HECKE_PRIME_SHORTER.md)
- [Overlapping prime supports](../../../research/arithmetic/HECKE_OVERLAPPING_CUBES.md)
- [Hidden arithmetic in shuffled graphs](../../../research/arithmetic/HECKE_SHUFFLED_GRAPH.md)
- [Changing the origin](../../../research/arithmetic/HECKE_SELMER_ORIGIN.md)
- [The threshold and the critical law](../../../research/arithmetic/HECKE_EXACT_SIXTEEN.md)
- [Exact groups of type (8,8)](../../../research/arithmetic/HECKE_EIGHT_COUNT.md)
- [Simultaneous stopping and the four-way constraint](../../../research/arithmetic/HECKE_TWO_MARKS.md)
- [Detecting exceptional fixed primes](../../../research/arithmetic/HECKE_FIXED_MARKS.md)
- [The critical window for a sparse basis](../../../research/arithmetic/HECKE_SPARSE_BASIS.md)

[Computations and supporting notes](TECHNICAL.md)

Build this volume from this directory with `python3 ../build.py --article IV`.
