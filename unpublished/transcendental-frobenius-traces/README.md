# Transcendental Frobenius traces and the limits of algebraic reciprocity

[Eight-page paper](transcendental-frobenius-traces.pdf) · [LaTeX source](main.tex) · [Edition and review record](metadata.json)

Draft for mathematical review. No submission or deposit.

**Main result.** For a continuous finitely ramified irreducible representation
over \(\mathbb C_p\) of the absolute Galois group of a number field, positive
upper density of nonzero algebraic Frobenius traces forces a finite
coefficient field. In the absence of descent, transcendental traces have
the same density as nonzero traces. The lower bound \(1/d^2\) is sharp.

## What to check

- The [density proof](../../research/arithmetic/FROBENIUS_TRACE_DENSITY.md)
  corresponds to Theorems 1.1 and 2.1 and the construction in Section 5.
  Lemma 2.3 chooses one conjugate before the joint monodromy group is
  known. Check that the spectral exclusion survives every power and that
  Proposition 3.2 handles repeated types on both sides.
- The upper bound for agreement in Corollary 1.2 counts exact equality.
  Its sharpness uses Arthur and Clozel, Chapter 3, Theorem 7.1, for the
  finite nilpotent factor only. Check local factors and the Frobenius
  convention. The discussion of the component and reciprocity formulations
  in the Lean source is contextual. No proof depends on that project.
- Proposition 6.1 extracts the criterion behind
  [the eigenform application](../../research/arithmetic/EIGENFORM_LIMIT.md#a-single-frobenius-trace-generates-the-tower).
  The article assumes the representation and its tests at 3 and 5.
  The construction of the eigenform sequence stays in the research note.

## Build and review

Run in this directory with TeX Live 2023 and latexmk 4.83.

```sh
SOURCE_DATE_EPOCH=1798502400 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=transcendental-frobenius-traces -interaction=nonstopmode -halt-on-error main.tex
```

The bibliography is included. A clean build from the source alone reproduced
the PDF byte for byte. All eight pages were inspected. The metadata records
the PDF-only AI reading and the changes made in response. Independent
specialist review remains open.
