# Sign–Equation Reconstruction of Hecke Algebras at 2

[Paper I](reconstruction.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

The integral comparison at 431 leads to a prime-level normal form. Paired weight-one forms also give a length-twelve block with even class number.

## Reading guide

The sign and Galois arguments lead to Theorem A. Section 3 gives the real cubic examples. The prime normal form and the defect are in Section 5. Appendices A and B provide the integral calculation at 431 and the modular-symbol certificates. Section 6 treats the missing tame equation and the paired forms giving the length-twelve comparison.

I is independent of the other articles. The supplementary sections cover P2 and P7. See the [map of the original proofs](../README.md#where-the-proofs-live).

Topic sources include [prime depth](../../../research/arithmetic/HECKE_PRIME_DEPTH.md) · [Atkin–Lehner freeness](../../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md) · [paired forms](../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_prime_depth.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_prime_depth.py)
- [check_sign_freeness.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py)
- [check_opening_operators.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_opening_operators.py)
- [check_manin_431.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py)
- [check_minimal_cubic_twelve.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_minimal_cubic_twelve.py)

## Review

Working draft based on the Hecke research notes and the earlier manuscript. Independent proof replay, blind reading, formal verification and external review remain outstanding. Check the integral comparison without a free Fricke sign, the paired forms at even class number and the hypotheses of the Hilbert variant. See the [series review record](../README.md#review).

Build from this directory with `python3 ../build.py --article I` or compile `reconstruction.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
