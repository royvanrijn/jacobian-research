# Sign–Equation Reconstruction of Hecke Algebras at 2

[Paper I](reconstruction.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

The level-431 calculation leads to a finite comparison test and the prime-level normal form.

## Reading guide

The sign and Galois arguments lead to Theorem A. Section 3 gives the real cubic examples. The prime normal form and the defect are in Section 5. Appendices A and B provide the integral calculation at 431 and the modular-symbol certificates.

I is independent of the other articles. The supplementary sections cover P2 and P7. See the [map of the original proofs](../README.md#where-the-proofs-live).

Topic sources include [prime depth](../../../research/arithmetic/HECKE_PRIME_DEPTH.md) · [Atkin–Lehner freeness](../../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_prime_depth.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_prime_depth.py)
- [check_sign_freeness.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py)
- [check_opening_operators.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_opening_operators.py)
- [check_manin_431.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py)

## Review

Working draft. Editorial separation of the monograph and its proof companion. No independent proof replay, blind-reader test, formal verification or external review of this edition. Check the integral comparison in the absence of a free Fricke sign and the hypotheses of the Hilbert variant. See the [series review record](../README.md#review).

Build from this directory with `python3 ../build.py --article I` or compile `reconstruction.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
