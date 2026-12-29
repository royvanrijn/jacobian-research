# Hecke Algebras and Arithmetic at 2. Volume III. Selmer Groups, Congruences and Rational Points

[Read Volume III](volume-iii.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

The pair at 5603 has limiting rank correlation −6/7. At 13361 rational points give reciprocal visible classes of order 32. The shifted logarithm law retains prescribed Selmer data.

Start with the difference of one in the two Selmer dimensions at 431. Chapter 2 shows how large the difference can become. Chapters 4–5 ask how to recover congruences from joint distributions. Chapter 6 recovers four-torsion over an arbitrary number field under the \(S_3\) hypothesis. Chapters 7–10 lead from joint primary laws to rational lines. At 13361 follow the sixteenth multiple of a transported Kummer class through Chapter 11. Chapter 12 returns to the pair at 5603 and asks how the two logarithms behave once the Selmer groups and lines are specified.

Volume I supplies the Hecke calculations. Volume II supplies the local Kummer calculation and the squarefree quotient lemma.

## Contents

- [Introduction](introduction.tex)
- [1. Local conditions and Selmer dimensions](connected-lines.tex)
- [2. Scalar raising and unbounded Selmer gaps](scalar-lines.tex)
- [3. Selmer ranks at squarefree levels](graphs.tex)
  - [Rank-zero twists and Tate–Shafarevich groups](rank-zero.tex)
  - [Finite Selmer parity and the depth of inertia](parity.tex)
- [4. Congruence depth and Selmer companionship](companionship.tex)
- [5. Reconstructing congruences from Selmer statistics](inverse-selmer.tex)
- [6. Recovering four-torsion from two-Selmer ranks](retention.tex)
- [7. Joint primary distributions](primary.tex)
- [8. From Selmer corank to rational and analytic rank](dyadic-converse.tex)
- [9. Large analytic ranks and joint moments](rank-tails.tex)
- [10. Rational Kummer lines and visibility](visibility.tex)
- [11. Reciprocal visibility in modular Jacobians](reciprocal.tex)
- [12. Logarithms of twists with prescribed Selmer data](logarithms.tex)
- [P5 · Rank zero at squarefree levels](P5.tex)
- [P6 · Counting levels by conductor](P6.tex)
- [P11 · Quadratic twists of a fixed newform](P11.tex)

## Proof sources

- [Split primes and the simultaneous prescription](../../../research/arithmetic/HECKE_SELMER_SPECTRUM.md)

- [Prime-level depth from the cubic field](../../../research/arithmetic/HECKE_PRIME_DEPTH.md)
- [Scalar level raising and the Selmer ranks of individual forms](../../../research/arithmetic/HECKE_SCALAR_SELMER.md)
- [Selmer companionship at a degree-one dyadic place](../../../research/arithmetic/HECKE_JOINT_PRIMARY.md)
- [What joint Selmer laws remember about congruences](../../../research/arithmetic/HECKE_SELMER_INVERSE.md)
- [What finiteness changes in the Selmer results](../../../research/arithmetic/HECKE_BSD.md)
- [Reciprocal visibility](../../../research/arithmetic/HECKE_RECIPROCAL_VISIBILITY.md)
- [Twist logarithms and finite Selmer data](../../../research/arithmetic/HECKE_TWIST_LOGARITHMS.md)

Chapter 8 uses the finiteness preprint and an auxiliary split ordinary prime. The [separate dyadic converse](../../../research/arithmetic/HECKE_DYADIC_CONVERSE.md) proposes a second route conditional on three estimates. The rank table uses the first route. Chapter 12 uses the adjoint calculation (J4) of Chapter 7 and proves the difference identity on the induced module.

[Computations and supporting notes](TECHNICAL.md)

Build this volume from this directory with `python3 ../build.py --article III`.
