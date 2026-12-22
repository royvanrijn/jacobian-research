# Sign–Equation Reconstruction II: Integral Level Raising

[Paper II](level-raising.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Exact pairs describe simultaneous level raising. The embedding dimension grows at fixed multiplicity in a tower. A sextic calculation gives five generators at one prime level.

## Reading guide

Section 2 describes simultaneous level raising. Section 4 determines the sign lattice. Section 5 treats growth at fixed multiplicity. Appendix A applies the sextic class-group test to the prime 1628697788147. P1 and P10 explain why the multiplicity at all seventeen earlier levels is two.

II uses the comparison, real cubics, ray counts and integral input of I. The supplementary sections cover P1, P3, P8, P10, P12 and P13. See the [map of the original proofs](../README.md#where-the-proofs-live).

Topic sources include [deformation comparison](../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) · [Atkin–Lehner freeness](../../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md) · [sextic test](../../../research/arithmetic/HECKE_ICOSAHEDRAL_FIVE.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_squarefree_431.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_431.py)
- [check_a5_transvection.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_transvection.py)
- [check_a5_readings.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_readings.py)
- [check_a5_sextic.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_sextic.py)

## Review

Working draft. Editorial separation of the monograph and its proof companion. No independent proof replay, blind-reader test, formal verification or external review of this edition. Check minimal lifting at the seventeen earlier levels and audit the sextic rank bound separately from the symbol examples. See the [series review record](../README.md#review).

Build from this directory with `python3 ../build.py --article II` or compile `level-raising.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
