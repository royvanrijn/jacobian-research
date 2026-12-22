# Sign–Equation Reconstruction III: What Determines a Hecke Product?

[Paper III](products.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Class groups and local readings control some products. Marked squares at 4799, the real action and a split comparison over an imaginary quadratic field exhibit distinct limits.

## Reading guide

Section 2 reconstructs dihedral products and compares the two characters at 354871. Sections 3 and 4 treat units and governing fields. The limits and distribution results follow. Appendices A–C contain the field certificate, the derived action at 17831 and the calculation at 231519. Section 7 treats filtered powers of individual operators. Appendices D and E compare the two real actions and locate an integral obstruction over the split imaginary quadratic field.

III uses the real cubic examples and local equations of I and the transvection theorem and cohomology of II. The supplementary sections cover P9 and the application at 17831 from P3. See the [map of the original proofs](../README.md#where-the-proofs-live).

Topic sources include [deformation comparison](../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) · [mixed product](../../../research/arithmetic/HECKE_MIXED_PRODUCT.md) · [dyadic class](../../../research/arithmetic/HECKE_DYADIC_CLASS.md) · [marked powers](../../../research/arithmetic/HECKE_FILTERED_SQUARES.md) · [real actions](../../../research/arithmetic/HECKE_REAL_BAR.md) · [split comparison](../../../research/arithmetic/HECKE_BIANCHI_COMPARISON.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_order17_orbits.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py)
- [check_marked_tower.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_marked_tower.py)
- [check_17831_symbols.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_17831_symbols.py)
- [check_filtered_squares.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_filtered_squares.py)
- [check_real_bar.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_real_bar.py)
- [check_bianchi_431_galois.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_431_galois.py)
- [check_bianchi_431.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_431.py)
- [check_bianchi_coefficients.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_coefficients.py)

## Review

Working draft based on the Hecke research notes and the earlier manuscript. Independent proof replay, blind reading, formal verification and external review remain outstanding. Check field and symbol certificates separately, including the precision argument over the split field. The modular origin of the stored tables needs independent confirmation. See the [series review record](../README.md#review).

Build from this directory with `python3 ../build.py --article III` or compile `products.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
