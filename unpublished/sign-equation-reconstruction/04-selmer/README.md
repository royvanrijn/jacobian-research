# Sign–Equation Reconstruction IV: Selmer Graphs and Lifting to Higher Powers of Two

[Paper IV](selmer.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Graph kernels lead to marked flags. A separate squarefree example has an elliptic primary group of exponent four.

## Reading guide

Sections 2 and 3 give the connected line and graph theorem. Section 4 treats prescribed pairings and Section 5 treats finite parity. Appendix A gives the squarefree order-four example. P5 includes the depth-nine calculations and the squarefree newform lemma.

IV uses the two local lines of I, the raised quotients of II and class calculations of III. The supplementary sections cover P5, P6, P11 and P14. See the [map of the original proofs](../README.md#where-the-proofs-live).

Topic sources include [prime depth](../../../research/arithmetic/HECKE_PRIME_DEPTH.md) · [squarefree four](../../../research/arithmetic/HECKE_SQUAREFREE_FOUR.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_selmer_line.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py)
- [check_squarefree_four.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_four.py)
- [check_raised_brandt.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_raised_brandt.py)

## Review

Working draft. Editorial separation of the monograph and its proof companion. No independent proof replay, blind-reader test, formal verification or external review of this edition. Review the counting hypotheses, including the use of preprints, the local hypotheses on level raising and the rank-zero implications. Check the tangent certificate against Appendix A. See the [series review record](../README.md#review).

Build from this directory with `python3 ../build.py --article IV` or compile `selmer.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
