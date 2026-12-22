# Sign–Equation Reconstruction V: The Manin Index from Four-Torsion

[Paper V](manin.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

A four-torsion calculation gives the missing differential at 431. Signs bound the Manin index, and the optimal quotient and its embedded dual can have different residual multiplicities.

## Reading guide

Section 2 begins with the lattice at 431 and its twists and continues with the semistable family. P4 proves the connected lattice and four-torsion formulas. Section 3 gives the sign bound and finite surveys. Section 4 compares the optimal quotient with its embedded dual, using the scalar type formula of II.

V uses the integral computation from I, the sign lattices of II and the connected lines and squarefree newform lemma of IV. The supplementary sections cover P4. See the [guide to the proofs](../README.md#where-the-proofs-live).

Topic sources include [prime depth](../../../research/arithmetic/HECKE_PRIME_DEPTH.md) · [optimal quotients](../../../research/arithmetic/HECKE_SCALAR_RAISES.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_manin_431.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py)
- [check_manin_1319.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_manin_1319.py)
- [check_manin_sign_bound.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_manin_sign_bound.py)
- [check_scalar_polarisation.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_scalar_polarisation.py)

## Review

Working draft supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. Check the exact higher-dimensional Manin formulation, the finite ranges of the sign bound and the distinction between the projected and embedded lattices. See the [series review record](../README.md#review).

At 1319 audit the integral path basis and the projection modulo four. In P4 verify the connected lattice before taking the quotient and the precision needed for the two quadratic lifts.

Build from this directory with `python3 ../build.py --article V` or compile `manin.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
