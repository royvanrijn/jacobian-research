# Hecke Algebras and Arithmetic at 2. Volume I. Paper 1. Reconstruction from Sign Actions and Local Galois Equations

[Paper 1](reconstruction.pdf) · [TeX](main.tex) · [Volume I](../README.md) · [Series](../../README.md) · [Metadata](metadata.json)

The integral comparison at 431 leads to a prime-level normal form. Paired weight-one forms also give a length-twelve block with even class number.

## Reading guide

The [introduction](introduction.tex) compares the marked ring with earlier \(2\)-adic comparisons and separates the two questions of Kilford and Wiese. [Corollary 2.8](fricke.tex) proves squarefree growth. [Theorem 5.1](prime-level.tex) treats the negative prime-discriminant family. The sign and Galois arguments lead to Theorem A. Section 3 gives the real cubic examples. The prime normal form and the defect are in Section 5. Appendices A and B provide the integral calculation at 431 and the modular-symbol certificates. Section 6 treats the missing tame equation and the paired forms giving the length-twelve comparison.

Paper 1 is independent of the other articles. The supplement is P2. The odd-characteristic comparison [P7](../../../../research/arithmetic/hecke-comparison/P7.tex) has its own proof in the research notes. See the [guide to the proofs](../../README.md#where-the-proofs-live).

Topic sources include [prime depth](../../../../research/arithmetic/HECKE_PRIME_DEPTH.md) · [Atkin–Lehner freeness](../../../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md) · [paired forms](../../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md).

The [cotangent calculations](../../../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md) supply the field tests. [Section 3](local-equations.tex) states the cubic Selmer conjecture with its upper bound, proves the twist grading and computes what a free extension with complete intersection fibre preserves. [Section 5](prime-level.tex) specialises the same Selmer bound to prime level.

[Computations and supporting notes](TECHNICAL.md)

Build from this directory with `python3 ../../build.py --article I.1` or compile `reconstruction.tex` from the [standalone export](../../sources.zip) with three passes of pdfLaTeX.
