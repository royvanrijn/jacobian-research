# Hecke Algebras and Arithmetic at 2. Volume I. Paper 3. What Determines a Hecke Product?

[Paper 3](products.pdf) · [TeX](main.tex) · [Volume I](../README.md) · [Series](../../README.md) · [Metadata](metadata.json)

Class groups and local readings control some products. At 431 one excess integral relation obstructs the minimal marked comparison over the imaginary quadratic fields of discriminants −7 and −31.

## Reading guide

Section 2 reconstructs dihedral products and compares the two characters at 354871. Sections 3 and 4 treat units and governing fields. [Section 5](cotangent.tex) distinguishes the scalar tangent of the odd trace algebra from its survival after adjoining the ordinary mark. The [research note](../../../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md) includes the field certificates and the row comparison. The distribution results follow. Appendices A–C contain the field certificate, the derived action at 17831 and the calculation at 231519. Section 7 treats filtered powers of individual operators and [regular determinants](witt.tex). The [Witt notes](../../../../research/arithmetic/HECKE_WITT.md) also compare packets across different orders. Appendix D locates an integral obstruction over the field of discriminant −7. Appendix E counts relations in both fields and explains the four dimensions lost on binary cohomology at discriminant −31. Appendix F compares the two ordinary units over the rational trace algebra. The kernel calculations in Appendices F and G assume the marks. [Appendix H](bianchi-full.tex) constructs the underlying representation and reduces that assumption to three local tests.

Paper 3 uses the real cubic examples and local equations of paper 1 and the transvection theorem and cohomology of paper 2. P9 treats minimal dihedral comparison. Appendix B applies the derived action to 17831. See the [guide to the proofs](../../README.md#where-the-proofs-live).

Topic sources include [deformation comparison](../../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) · [mixed product](../../../../research/arithmetic/HECKE_MIXED_PRODUCT.md) · [dyadic class](../../../../research/arithmetic/HECKE_DYADIC_CLASS.md) · [marked powers](../../../../research/arithmetic/HECKE_FILTERED_SQUARES.md) · [real actions](../../../../research/arithmetic/HECKE_REAL_BAR.md) · [split comparison](../../../../research/arithmetic/HECKE_BIANCHI_COMPARISON.md) · [two-field comparison](../../../../research/arithmetic/HECKE_BIANCHI_31.md) · [ordinary marks](../../../../research/arithmetic/HECKE_BIANCHI_MARKS.md).

The [slice calculations](../../../../research/arithmetic/HECKE_SLICE_PROFILES.md) supply the tables at 4481 and 11321 and the larger database of tight ideals. See the [class groups and slices](../../../../research/arithmetic/HECKE_GENUS_AND_SLICES.md) and the reconstructions with [one](../../../../research/arithmetic/HECKE_ONE_CYCLIC_FACTOR.md) and [two cyclic factors](../../../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md). The full database classification and the auxiliary grading tests remain in the supporting notes.

The rank certificate in [Section 3](units.tex) detects class characters. For a cubic field of prime discriminant \(-p\) split completely at two, write \(h\) for its \(2\)-class rank, \(C\) for the good odd trace algebra and \(A\) for the full block. The [weight-one parity argument](../../../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#the-scalar-direction-at-arbitrary-cubic-class-rank) gives a scalar tangent on \(C\) and \(e(C)\ge h+1\). Whether that tangent extends to \(A\) is a separate question.

For a nontrivial cyclic 2-class group, start with the table in [§5.7](cotangent.tex). The [sign test](../../../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#the-only-possible-loss-for-a-cyclic-cubic-class-group) gives \(e(C)=3\) and makes \(e(A)=4\) equivalent to survival of \(1+U_p\). Section 5.8 follows the table in order, first treating class number twice an odd number, then transverse columns and the two aligned cases. The last aligned test counts maps to \(\mathbb Z/4\). Section 5.9 gives a separate sufficient condition for sharp slice rank. Paper 1 supplies the upper bound and uses none of the case distinctions in Paper 3.

[Computations and supporting notes](TECHNICAL.md)

Build from this directory with `python3 ../../build.py --article I.3` or compile `products.tex` from the [standalone export](../../sources.zip) with three passes of pdfLaTeX.
