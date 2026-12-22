# Sign–Equation Reconstruction III: What Determines a Hecke Product?

[Paper III](products.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Two characters of the same field, a determinant pencil and a least governing field illustrate progressively finer tests.

## Reading guide

Section 2 reconstructs dihedral products and compares the two characters at 354871. Sections 3 and 4 treat units and governing fields. The limits and distribution results follow. Appendices A–C contain the field certificate, the derived action at 17831 and the calculation at 231519.

III uses the real cubic examples and local equations of I and the transvection theorem and cohomology of II. The supplementary sections cover P9 and the application at 17831 from P3. See the [map of the original proofs](../README.md#where-the-proofs-live).

Topic sources include [deformation comparison](../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) · [mixed product](../../../research/arithmetic/HECKE_MIXED_PRODUCT.md) · [dyadic class](../../../research/arithmetic/HECKE_DYADIC_CLASS.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_order17_orbits.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py)
- [check_marked_tower.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_marked_tower.py)
- [check_17831_symbols.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_17831_symbols.py)

## Review

Working draft. Editorial separation of the monograph and its proof companion. No independent proof replay, blind-reader test, formal verification or external review of this edition. Check the field and symbol certificates separately. Distinguish results on decoded tables from assertions about their modular origin. See the [series review record](../README.md#review).

Build from this directory with `python3 ../build.py --article III` or compile `products.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
