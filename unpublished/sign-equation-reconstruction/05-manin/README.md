# Sign–Equation Reconstruction V: The Manin Index from Four-Torsion

[Paper V](manin.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

The extra operator of the 431 block reappears after projection and division by two. At 1319 the differential quotient has order four.

## Reading guide

Section 2 begins with the lattice at 431 and its twists and continues with the semistable family. P4 proves the connected lattice and four-torsion formulas.

V uses the integral computation from I, the sign lattices of II and the connected lines and squarefree newform lemma of IV. The supplementary sections cover P4. See the [map of the original proofs](../README.md#where-the-proofs-live).

Topic sources include [prime depth](../../../research/arithmetic/HECKE_PRIME_DEPTH.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_manin_431.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py)
- [check_manin_1319.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_manin_1319.py)

## Review

Working draft. Editorial separation of the monograph and its proof companion. No independent proof replay, blind-reader test, formal verification or external review of this edition. Recheck the precise higher-dimensional Manin formulation and the difference between projected and full coefficient lattices. See the [series review record](../README.md#review).

Build from this directory with `python3 ../build.py --article V` or compile `manin.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
