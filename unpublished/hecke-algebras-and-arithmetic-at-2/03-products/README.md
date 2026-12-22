# Hecke Algebras and Arithmetic at 2. Volume I. Paper 3. What Determines a Hecke Product?

[Paper 3](products.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Class groups and local readings control some products. At 431 one excess integral relation obstructs the minimal marked comparison over the imaginary quadratic fields of discriminants −7 and −31.

## Reading guide

Section 2 reconstructs dihedral products and compares the two characters at 354871. Sections 3 and 4 treat units and governing fields. The limits and distribution results follow. Appendices A–C contain the field certificate, the derived action at 17831 and the calculation at 231519. Section 7 treats filtered powers of individual operators. Appendices D and E compare the two real actions and locate an integral obstruction over the field of discriminant −7. Appendix F counts relations in both fields and explains the four dimensions lost on binary cohomology at discriminant −31. Appendix G compares the two ordinary units over the rational trace algebra. The last two kernel statements assume the marked representation exists.

Paper 3 uses the real cubic examples and local equations of paper 1 and the transvection theorem and cohomology of paper 2. P9 treats minimal dihedral comparison. Appendix B applies the derived action to 17831. See the [guide to the proofs](../README.md#where-the-proofs-live).

Topic sources include [deformation comparison](../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) · [mixed product](../../../research/arithmetic/HECKE_MIXED_PRODUCT.md) · [dyadic class](../../../research/arithmetic/HECKE_DYADIC_CLASS.md) · [marked powers](../../../research/arithmetic/HECKE_FILTERED_SQUARES.md) · [real actions](../../../research/arithmetic/HECKE_REAL_BAR.md) · [split comparison](../../../research/arithmetic/HECKE_BIANCHI_COMPARISON.md) · [two-field comparison](../../../research/arithmetic/HECKE_BIANCHI_31.md) · [ordinary marks](../../../research/arithmetic/HECKE_BIANCHI_MARKS.md).

## Computations

- [check_bianchi_marks.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_marks.py)
The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_order17_orbits.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py)
- [check_marked_tower.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_marked_tower.py)
- [check_17831_symbols.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_17831_symbols.py)
- [check_filtered_squares.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_filtered_squares.py)
- [check_real_bar.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_real_bar.py)
- [check_bianchi_31.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_31.py)
- [check_bianchi_431_galois.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_431_galois.py)
- [check_bianchi_431.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_431.py)
- [check_bianchi_coefficients.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_coefficients.py)

## Review

Working draft supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. Check field and symbol certificates separately, including the precision argument over the split field. The modular origin of the stored tables needs independent confirmation. Check the two relation counts, nonprincipal cusp incidences and stabilisers in Appendix F. See the [series review record](../README.md#review).

At 354871 the field calculation covers 952 elements per orbit. The polygon test uses four inert primes. The symbol calculation verifies Hilbert functions and leaves identification of the marked kernel to the proof. In §6.2 check the uniform divisor estimate near the square root and the transfer from quartic counts to radical layers. In P9 check Fricke descent one genus variable at a time and the genus norm in the negative integral sign image.

Build from this directory with `python3 ../build.py --article III` or compile `products.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
