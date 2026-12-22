# Sign–Equation Reconstruction IV: Selmer Graphs and Lifting to Higher Powers of Two

[Paper IV](selmer.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

At levels above 431, residual Selmer dimensions can differ arbitrarily with all signs and the connected line fixed. Higher pairings govern a separate family of twist laws.

## Reading guide

Sections 2 and 3 give the connected line and graph theorem. Section 4 treats prescribed pairings and Section 5 treats finite parity. Appendix A gives the squarefree order-four example. P5 includes the squarefree newform lemma. Section 6 gives unbounded gaps with fixed signs and line. Sections 7–9 treat second pairings on products of primes, shared planes and the first separation of marked images. Appendix B gives the squarefree exponent-eight example. P5 continues through depth ten.

IV uses the two local lines of I, the raised quotients of II and class calculations of III. The supplementary sections cover P5, P6, P11 and P14. See the [map of the original proofs](../README.md#where-the-proofs-live).

Topic sources include [prime depth](../../../research/arithmetic/HECKE_PRIME_DEPTH.md) · [squarefree four](../../../research/arithmetic/HECKE_SQUAREFREE_FOUR.md) · [fixed signs](../../../research/arithmetic/HECKE_SCALAR_SELMER.md) · [second pairings](../../../research/arithmetic/HECKE_PRIME_PAIRING.md) · [shared planes](../../../research/arithmetic/HECKE_SHARED_PLANES.md) · [joint law](../../../research/arithmetic/HECKE_JOINT_PRIMARY.md) · [squarefree eight](../../../research/arithmetic/HECKE_SQUAREFREE_EIGHT.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_selmer_line.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py)
- [check_squarefree_four.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_four.py)
- [check_raised_brandt.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_raised_brandt.py)
- [check_scalar_selmer.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_scalar_selmer.py)
- [check_prime_pairing.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_prime_pairing.py)
- [check_pairing_graph.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_pairing_graph.py)
- [check_shared_planes.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_shared_planes.py)
- [check_selmer_companionship.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_companionship.py)
- [check_squarefree_eight.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_eight.py)
- [check_raised_reciprocity.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_raised_reciprocity.py)

## Review

Working draft based on the Hecke research notes and the earlier manuscript. Independent proof replay, blind reading, formal verification and external review remain outstanding. Audit the isolated lifts and local Kummer conditions, the counting hypotheses, the use of preprints and the rank-zero implications. Check the two halving certificates separately. See the [series review record](../README.md#review).

Build from this directory with `python3 ../build.py --article IV` or compile `selmer.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
